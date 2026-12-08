/*
 * methylcall.c -- the MethylCall command: mcall.mcall_main() of methylGrapher.
 *
 * The work is done by the kernel of the mgcall program (kernel.c): it reads the graph and the
 * alignments once, with all threads, and writes the lines that the Python program writes with
 * one worker, sorted by segment and position. Input that it does not reproduce exactly is
 * declined before anything is written.
 */
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cgval.h"
#include "genotype.h"
#include "kernel.h"
#include "methylcall.h"
#include "pynum.h"
#include "replacement.h"
#include "util.h"
#include "workdir.h"

#define RATIO_TABLE_MAX 1024
#define MAX_THREADS 65536

/*
 * A testing or diagnostic setting from the environment; unset means 0. The names are
 * METHYLGRAPHERC_<name>, and those the same settings have in mgcall and in methylGrapher's own
 * fast engine.
 */
static long long setting(const char *name, long long maximum)
{
    static const char *const prefixes[] = {"METHYLGRAPHERC_", "MGCALL_", "METHYLGRAPHER_FASTCALL_"};
    char full[80];
    const char *text = NULL;
    for (size_t i = 0; i < sizeof prefixes / sizeof *prefixes && !text; i++) {
        snprintf(full, sizeof full, "%s%s", prefixes[i], name);
        text = getenv(full);
    }
    if (!text) return 0;
    int64_t v;
    if (py_parse_int(text, strlen(text), &v) != PY_INT_OK || v < 0 || v > maximum)
        die("%s=%s: expected a whole number from 0 to %lld", full, text, maximum);
    return v;
}

typedef struct {
    uint32_t max;     /* the highest coverage in the table */
    uint32_t *offset; /* text of methylated / coverage: blob[offset[i] .. offset[i + 1]), i = (coverage - 1)(coverage + 2) / 2 + methylated */
    char *blob;
} ratio_table;

/* f"{methylated / coverage}" for every coverage up to t->max */
static void build_ratio_table(ratio_table *t)
{
    const size_t entries = (size_t)t->max * (t->max + 1) / 2 + t->max;
    t->offset = xmalloc((entries + 1) * sizeof(uint32_t));
    t->blob = xmalloc(entries * PY_FLOAT_REPR_MAX);
    uint32_t position = 0;
    size_t i = 0;
    for (uint32_t coverage = 1; coverage <= t->max; coverage++)
        for (uint32_t methylated = 0; methylated <= coverage; methylated++) {
            t->offset[i++] = position;
            position += (uint32_t)py_float_repr((double)methylated / (double)coverage, t->blob + position);
        }
    t->offset[i] = position;
}

static int format_ratio(uint64_t methylated, uint64_t coverage, char *out)
{
    return py_float_repr((double)methylated / (double)coverage, out);
}

static void check(mg_ctx *ctx, int code)
{
    if (code == MG_OK) return;
    if (code == MG_EUNSUPPORTED) unsupported("%s", mg_errmsg(ctx));
    die("%s", mg_errmsg(ctx));
}

static void check_while_writing(mg_ctx *ctx, int code)
{
    if (code == MG_OK) return;
    die("%s%s; the result files are incomplete", mg_errmsg(ctx), code == MG_EUNSUPPORTED ? " (not supported)" : "");
}

void methylcall_main(const methylcall_options *o)
{
    const double started = wall_seconds();
    /* until the first result file is opened, a run that is declined has left everything as it was */
    set_unsupported_note("MethylCall has not written anything");

    /* the Python program does not start with fewer than one worker */
    if (o->threads < 1) die("-t: the number of threads must be at least 1");
    if (o->threads > MAX_THREADS) die("-t: more than %d threads are not supported", MAX_THREADS);

    char *gfa_path = xasprintf("%s.wl.gfa", o->index_prefix);
    char *replacement_path = xasprintf("%s.wl.node.replacement.json", o->index_prefix);
    char *alignment_path = xasprintf("%s/alignment.gaf", o->work_dir);
    char *methylation_path = path_join(o->work_dir, "graph.methyl");
    char *genotype_path = path_join(o->work_dir, "genotype.info.txt");
    char *report_path = xasprintf("%s/report.txt", o->work_dir);
    const char *tmp_dir = (o->tmp_dir && o->tmp_dir[0]) ? o->tmp_dir : o->work_dir;

    const char *inputs[4] = {gfa_path, alignment_path, o->genotyping ? replacement_path : NULL, NULL};
    const char *outputs[3] = {methylation_path, genotype_path, NULL};
    name_list leftovers = workdir_check(inputs, outputs, o->work_dir, o->genotyping, o->threads);
    const long long chunk_bytes = setting("CHUNK_BYTES", 1ll << 40);
    const long long bucket_bits = setting("BUCKET_BITS", 24);
    const long long pass_bytes = setting("PASS_BYTES", 1ll << 40);
    const long long hugepages = setting("HUGEPAGES", 1);
    const long long survey = setting("SURVEY", 1);
    const long long ratio_table_max = setting("RATIO_TABLE", RATIO_TABLE_MAX);
    if (o->cg_only && o->genotyping) cg_table_precheck(o->index_prefix);
    workdir_probe(o->work_dir);

    mg_ctx *ctx = mg_create(o->threads > 1024 ? 1024 : (int)o->threads, tmp_dir);
    if (!ctx) die("out of memory");
    /* base quality below 20 is ignored; a site needs 3 reads on its two main alleles */
    mg_set_options(ctx, o->minimum_identity, o->minimum_mapq, o->discard_multimapped, o->cg_only, o->genotyping, 20, 3);
    mg_set_text_encoding(ctx, 1);
    mg_set_tuning(ctx, (uint64_t)chunk_bytes, (int)bucket_bits, (uint64_t)pass_bytes);
    mg_set_hugepages((int)hugepages);
    mg_set_survey(ctx, (int)survey);
    double stats[24];

    check(ctx, mg_load_gfa(ctx, gfa_path));
    mg_stats(ctx, stats);
    logmsg("graph: %.0f segments, %.0f bases, loaded in %.1fs (CPU %.0fs, %.0fs of it in the kernel)", stats[9], stats[10],
           stats[11], stats[16], stats[20]);

    if (o->genotyping) {
        const double t0 = wall_seconds();
        const int rc = mg_load_replacements(ctx, replacement_path);
        if (rc == 1) replacements_load_general(ctx, replacement_path); /* not the usual layout */
        else check(ctx, rc);
        logmsg("node replacement table read in %.1fs", wall_seconds() - t0);
    }

    check(ctx, mg_map(ctx, alignment_path));
    mg_stats(ctx, stats);
    uint64_t counters[4];
    mg_counters(ctx, counters);
    logmsg("alignments: %llu records in %.1fs (CPU %.0fs, %.0fs of it in the kernel), %.0f methylation and %.0f genotype "
           "observations, %.2f GiB of temporary data",
           (unsigned long long)counters[0], stats[12], stats[17], stats[21], stats[5], stats[6],
           (stats[7] + stats[8]) / 1073741824.0);

    double phred[128];
    if (o->genotyping) {
        py_phred_table(phred);
        check(ctx, mg_reduce_g(ctx, phred));
    }
    /* Nothing can be declined any more, and no result file has been opened yet. */
    workdir_remove_leftovers(o->work_dir, &leftovers);
    set_unsupported_note("the output of this step is incomplete");

    const double t_decide = wall_seconds();
    genotype_result genotypes = {NULL, 0};
    FILE *genotype_file = fopen(genotype_path, "w");
    if (!genotype_file) die("cannot create %s: %s", genotype_path, strerror(errno));
    if (o->genotyping) genotypes = genotype_finish(ctx, genotype_file, genotype_path, o->compensated_sum);
    if (fclose(genotype_file) != 0) die("cannot write %s: %s", genotype_path, strerror(errno));
    if (genotypes.count == 0 && remove(genotype_path) != 0) die("cannot remove %s: %s", genotype_path, strerror(errno));
    if (o->genotyping) {
        mg_stats(ctx, stats);
        logmsg("genotyping: pile-up in %.1fs (CPU %.0fs, %.0fs of it in the kernel), %llu sites reported in %.1fs", stats[13],
               stats[18], stats[22], (unsigned long long)genotypes.count, wall_seconds() - t_decide);
    }

    ratio_table ratios = {ratio_table_max ? (uint32_t)ratio_table_max : RATIO_TABLE_MAX, NULL, NULL};
    build_ratio_table(&ratios);
    uint64_t lines = 0;
    check_while_writing(ctx, mg_reduce_m(ctx, methylation_path, genotypes.coordinates, genotypes.count, ratios.offset,
                                         ratios.blob, ratios.max, format_ratio, &lines));
    mg_stats(ctx, stats);
    logmsg("methylation: %llu lines written in %.1fs (CPU %.0fs, %.0fs of it in the kernel)", (unsigned long long)lines,
           stats[14], stats[19], stats[23]);
    mg_destroy(ctx);
    free(genotypes.coordinates);
    free(ratios.offset);
    free(ratios.blob);

    FILE *report = fopen(report_path, "a");
    if (!report) die("cannot write %s: %s", report_path, strerror(errno));
    fprintf(report,
            "\nTotal aligned reads: %llu\nTotal multi-mapped reads: %llu\n"
            "Low confidence count (low quality alignment in terms of block length and MapQ): %llu\n",
            (unsigned long long)counters[0], (unsigned long long)counters[1], (unsigned long long)counters[2]);
    if (fclose(report) != 0) die("cannot write %s: %s", report_path, strerror(errno));

    if (o->cg_only && o->genotyping) cg_validation(o->index_prefix, o->work_dir);

    logmsg("done in %.1fs", wall_seconds() - started);
    free(gfa_path);
    free(replacement_path);
    free(alignment_path);
    free(methylation_path);
    free(genotype_path);
    free(report_path);
}
