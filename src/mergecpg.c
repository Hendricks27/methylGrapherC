/*
 * mergecpg.c -- the MergeCpG command: utility.merge_graph_cytosines(), with
 * utility.graph_methyl_cytosine_reader() for the result of MethylCall.
 *
 * A cytosine is known to the Python code by two strings, its segment and its position, as they
 * are written in the files: (segID, pos). Here that pair is one string, "segID<tab>pos", which
 * is how the two stand next to each other in every line they are read from.
 */
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "mergecpg.h"
#include "pyio.h"
#include "pytext.h"
#include "util.h"

/* two fields of a line that follow each other, with the tab between them */
static span pair_of(span first, span second)
{
    span pair = {first.s, (size_t)(second.s + second.n - first.s)};
    return pair;
}

/* cytosine_data: {segID: {pos: (met, cov)}} for the cytosines in CG context */
typedef struct {
    strtab keys;
    int64_t *met, *cov;
    size_t cap;
} cytosine_table;

static void read_cytosines(const char *path, cytosine_table *t)
{
    strtab_init(&t->keys);
    t->met = t->cov = NULL;
    t->cap = 0;

    line_reader *r = lr_must_open(path, 0);
    fields f = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(r, &line, &n, &terminated)) {
        lineno++;
        const span text = span_strip(line, n);
        split_tabs(&f, text.s, text.n);
        /* segID, pos, strand, context, unmet, met, cov, ml = l */
        if (f.n != 8)
            die("%s: line %llu: %zu fields where 8 are expected (Python: ValueError)", path, lineno, f.n);
        int64_t met, cov;
        if (!py_int_field(f.f[5], "a count of methylated reads in the methylation file", &met))
            die("%s: line %llu: the count of methylated reads is not a whole number (Python: ValueError)", path, lineno);
        if (!py_int_field(f.f[6], "a coverage in the methylation file", &cov))
            die("%s: line %llu: the coverage is not a whole number (Python: ValueError)", path, lineno);
        if (!span_is(f.f[3], "CG")) continue;

        const span key = pair_of(f.f[0], f.f[1]);
        const uint32_t id = strtab_intern(&t->keys, key.s, key.n, NULL);
        if (id >= t->cap) {
            t->cap = t->cap ? t->cap * 2 : 1024;
            t->met = xrealloc(t->met, t->cap * sizeof *t->met);
            t->cov = xrealloc(t->cov, t->cap * sizeof *t->cov);
        }
        t->met[id] = met; /* a cytosine that is there again replaces the earlier one */
        t->cov[id] = cov;
    }
    fields_free(&f);
    lr_close(r);
}

/* false_positive_cytosines: the cytosines of the genotype file, if there is one */
static void read_genotyped(const char *path, strtab *set)
{
    strtab_init(set);
    struct stat st;
    if (stat(path, &st) != 0) return; /* os.path.exists() */

    line_reader *r = lr_must_open(path, 0);
    fields f = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(r, &line, &n, &terminated)) {
        lineno++;
        const span text = span_strip(line, n);
        split_tabs(&f, text.s, text.n);
        /* segID, pos, *others = l */
        if (f.n < 2) die("%s: line %llu: a line with fewer than 2 fields (Python: ValueError)", path, lineno);
        const span key = pair_of(f.f[0], f.f[1]);
        strtab_intern(set, key.s, key.n, NULL);
    }
    fields_free(&f);
    lr_close(r);
}

/* merge_graph_cytosines(cpg_fp, cytosine_fp, genotype_cytosine_fp, out_fp, full_position=False) */
static void merge_graph_cytosines(const char *cpg_fp, const char *cytosine_fp, const char *genotype_cytosine_fp,
                                  const char *out_fp)
{
    cytosine_table cytosine_data;
    read_cytosines(cytosine_fp, &cytosine_data);
    strtab false_positive_cytosines;
    read_genotyped(genotype_cytosine_fp, &false_positive_cytosines);

    FILE *out = out_open(out_fp); /* before the list of CpGs is opened, as in the Python code */
    line_reader *r = lr_must_open(cpg_fp, 0);
    fields f = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(r, &line, &n, &terminated)) {
        lineno++;
        const span text = span_strip(line, n);
        split_tabs(&f, text.s, text.n);
        /* cpg_ind, segID1, pos1, segID2, pos2, *tags = ... */
        if (f.n < 5) die("%s: line %llu: a line with fewer than 5 fields (Python: ValueError)", cpg_fp, lineno);
        const span cytosines[2] = {pair_of(f.f[1], f.f[2]), pair_of(f.f[3], f.f[4])};

        if (strtab_find(&false_positive_cytosines, cytosines[0].s, cytosines[0].n) != STRTAB_NONE ||
            strtab_find(&false_positive_cytosines, cytosines[1].s, cytosines[1].n) != STRTAB_NONE)
            continue;

        /* each of the two numbers has at most 18 digits, so the sums are exact */
        int64_t met = 0, cov = 0;
        for (int i = 0; i < 2; i++) {
            const uint32_t id = strtab_find(&cytosine_data.keys, cytosines[i].s, cytosines[i].n);
            if (id == STRTAB_NONE) continue;
            met += cytosine_data.met[id];
            cov += cytosine_data.cov[id];
        }
        if (cov == 0) continue;

        if (f.f[0].n) fwrite(f.f[0].s, 1, f.f[0].n, out);
        fprintf(out, "\t%lld\t%lld\n", (long long)met, (long long)cov);
    }
    fields_free(&f);
    lr_close(r);
    out_close(out, out_fp);

    strtab_free(&cytosine_data.keys);
    free(cytosine_data.met);
    free(cytosine_data.cov);
    strtab_free(&false_positive_cytosines);
}

void merge_cpg(const char *index_prefix, const char *work_dir)
{
    char *graph_all_cpg_fp = xasprintf("%s.cpg.tsv", index_prefix);
    char *cytosine_fp = xasprintf("%s/graph.methyl", work_dir);
    char *genotype_cytosine_fp = xasprintf("%s/genotype.info.txt", work_dir);
    char *merged_cytosine_in_cpg_context_fp = xasprintf("%s/graph.cpg.tsv", work_dir);

    merge_graph_cytosines(graph_all_cpg_fp, cytosine_fp, genotype_cytosine_fp, merged_cytosine_in_cpg_context_fp);

    free(graph_all_cpg_fp);
    free(cytosine_fp);
    free(genotype_cytosine_fp);
    free(merged_cytosine_in_cpg_context_fp);
}
