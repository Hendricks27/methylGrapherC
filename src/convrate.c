/*
 * convrate.c -- the ConversionRate command: utility.estimate_conversion_rate() and
 * utility.estimate_conversion_rate_print().
 *
 * The lambda phage genome is unmethylated, so every cytosine of its segment that is read as
 * unconverted is one that the bisulfite treatment missed.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "convrate.h"
#include "pyio.h"
#include "pynum.h"
#include "pytext.h"
#include "util.h"

/* Up to here an integer is a double without rounding, and a / b of two integers is what Python's is. */
#define EXACT_LIMIT 9007199254740992ll /* 2^53 */

/* conversion_rate_by_context: {context: [unmet, cov]}, in the order the contexts are met */
typedef struct {
    strtab contexts;
    int64_t *unmet, *cov;
    size_t cap;
} context_sums;

static void add_to(int64_t *sum, int64_t value)
{
    /* Python's integers have no limit; a sum that leaves 64 bits is not followed */
    if (__builtin_add_overflow(*sum, value, sum))
        unsupported("the counts on the lambda phage segment add up to a number beyond 64 bits");
}

/* unmet / cov of two Python integers */
static double ratio(int64_t unmet, int64_t cov, const char *graph_methyl_fp)
{
    if (cov == 0)
        die("%s: the coverages of a context on the lambda phage segment add up to 0 (Python: ZeroDivisionError)",
            graph_methyl_fp);
    if (unmet > EXACT_LIMIT || unmet < -EXACT_LIMIT || cov > EXACT_LIMIT || cov < -EXACT_LIMIT)
        unsupported("the counts on the lambda phage segment add up to a number beyond 2^53");
    return (double)unmet / (double)cov;
}

static void add_percent(strbuf *out, const char *label, const context_sums *sums, const double *rates, const char *context)
{
    sb_adds(out, label);
    const uint32_t id = strtab_find(&sums->contexts, context, strlen(context));
    if (id == STRTAB_NONE)
        sb_adds(out, "Not available\n");
    else
        sb_printf(out, "%.2f%%\n", rates[id] * 100); /* f"{rate * 100:.2f}%" */
}

void conversion_rate_print(const char *index_prefix, const char *work_dir)
{
    static const char marker[] = "Insert lambda phage genome into genome graph as segment: ";
    const size_t marker_len = sizeof marker - 1;
    const unsigned char *line;
    size_t n;
    int terminated;
    fields f = {NULL, 0, 0};

    /* the segment of the lambda phage genome, from the report of PrepareGenome */
    char *index_report_fp = xasprintf("%s.prepare.genome.report.txt", index_prefix);
    line_reader *r = lr_must_open(index_report_fp, 0);
    char *lambda_segment_id = NULL;
    size_t lambda_segment_id_len = 0;
    while (lr_must_next(r, &line, &n, &terminated)) {
        if (n < marker_len || memcmp(line, marker, marker_len) != 0) continue;
        split_blank(&f, line, n); /* l.strip().split()[-1] */
        const span last = f.f[f.n - 1];
        lambda_segment_id = xmalloc(last.n + 1);
        memcpy(lambda_segment_id, last.s, last.n);
        lambda_segment_id[last.n] = 0;
        lambda_segment_id_len = last.n;
        break;
    }
    lr_close(r);
    if (!lambda_segment_id)
        die("Cannot find lambda phage segment id in the index report file. Did you run PrepareGenome with spike-in "
            "genome? (Python: Exception)");

    context_sums sums;
    strtab_init(&sums.contexts);
    sums.unmet = sums.cov = NULL;
    sums.cap = 0;

    char *graph_methyl_fp = xasprintf("%s/graph.methyl", work_dir);
    r = lr_must_open(graph_methyl_fp, 0);
    unsigned long long lineno = 0;
    while (lr_must_next(r, &line, &n, &terminated)) {
        lineno++;
        split_blank(&f, line, n); /* l.strip().split() */
        if (f.n == 0 || f.f[0].n != lambda_segment_id_len || memcmp(f.f[0].s, lambda_segment_id, lambda_segment_id_len) != 0)
            continue;

        /* context = l[3]; unmet = int(l[4]); cov = int(l[6]) */
        int64_t unmet, cov;
        if (f.n < 5)
            die("%s: line %llu: a line of the lambda phage segment with fewer than 7 fields (Python: IndexError)",
                graph_methyl_fp, lineno);
        if (!py_int_field(f.f[4], "a count of unmethylated reads in the methylation file", &unmet))
            die("%s: line %llu: the count of unmethylated reads is not a whole number (Python: ValueError)", graph_methyl_fp,
                lineno);
        if (f.n < 7)
            die("%s: line %llu: a line of the lambda phage segment with fewer than 7 fields (Python: IndexError)",
                graph_methyl_fp, lineno);
        if (!py_int_field(f.f[6], "a coverage in the methylation file", &cov))
            die("%s: line %llu: the coverage is not a whole number (Python: ValueError)", graph_methyl_fp, lineno);
        if (cov == 0) continue;

        int added;
        const uint32_t id = strtab_intern(&sums.contexts, f.f[3].s, f.f[3].n, &added);
        if (id >= sums.cap) {
            sums.cap = sums.cap ? sums.cap * 2 : 16;
            sums.unmet = xrealloc(sums.unmet, sums.cap * sizeof *sums.unmet);
            sums.cov = xrealloc(sums.cov, sums.cap * sizeof *sums.cov);
        }
        if (added) sums.unmet[id] = sums.cov[id] = 0;
        add_to(&sums.unmet[id], unmet);
        add_to(&sums.cov[id], cov);
    }
    fields_free(&f);
    lr_close(r);

    /* the rate of every context, in the order of the dict, and of all of them together */
    const size_t ncontexts = sums.contexts.count;
    double *rates = xmalloc((ncontexts ? ncontexts : 1) * sizeof *rates);
    int64_t unmet_total = 0, cov_total = 0;
    for (size_t i = 0; i < ncontexts; i++) {
        rates[i] = ratio(sums.unmet[i], sums.cov[i], graph_methyl_fp);
        add_to(&unmet_total, sums.unmet[i]);
        add_to(&cov_total, sums.cov[i]);
    }

    strbuf res = {NULL, 0, 0};
    sb_adds(&res, "Overall conversion rate: ");
    if (cov_total == 0) {
        sb_adds(&res, "Not available\n");
    } else {
        char number[PY_FLOAT_REPR_MAX];
        py_float_repr(ratio(unmet_total, cov_total, graph_methyl_fp) * 100, number); /* str(overall_rate * 100) */
        sb_adds(&res, number);
        sb_addc(&res, '\n');
    }
    add_percent(&res, "CG context conversion rate: ", &sums, rates, "CG");
    add_percent(&res, "CHG context conversion rate: ", &sums, rates, "CHG");
    add_percent(&res, "CHH context conversion rate: ", &sums, rates, "CHH");
    sb_addc(&res, '\n'); /* print(s) */
    out_write(res.s, res.n);

    sb_free(&res);
    free(rates);
    strtab_free(&sums.contexts);
    free(sums.unmet);
    free(sums.cov);
    free(graph_methyl_fp);
    free(lambda_segment_id);
    free(index_report_fp);
}
