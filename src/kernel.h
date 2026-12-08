/*
 * kernel.h -- interface of the computing kernel (kernel.c).
 *
 * The kernel reads the graph and the alignments and piles up methylation calls and genotype
 * evidence. What it leaves to the caller is everything that has to come out the way Python
 * prints it: the final genotype decision and all numbers written as text.
 *
 * Every function that returns int returns 0 or one of the codes below; mg_errmsg() then says why.
 */
#ifndef MGCALL_KERNEL_H
#define MGCALL_KERNEL_H

#include <stdint.h>

#define MG_OK 0
#define MG_EUNSUPPORTED 1 /* input outside what the kernel reproduces exactly */
#define MG_ESYS 2         /* I/O or memory failure */

typedef struct mg_ctx mg_ctx;

/* One site handed back for the final genotype decision. */
typedef struct {
    uint64_t g;         /* graph coordinate (segment offset + position) */
    uint32_t seg_id;
    uint32_t seg_pos;
    double l0;          /* likelihood products: homozygous reference, homozygous converted */
    double l1;
    uint32_t ref_count;
    uint32_t conv_count;
    uint32_t combined;  /* coverage of the two most frequent bases */
    uint8_t kind;       /* 0: only converted base, 1: ref not in top two, 2: needs Bayes */
    char ref;
    char a0;            /* the two most frequent bases (a1 is 0 if there is only one) */
    char a1;
} mg_site;

/* Writes the text of methylated / coverage to out (at most 40 bytes) and returns its length. */
typedef int (*mg_ratio_cb)(uint64_t methylated, uint64_t coverage, char *out);

int mg_abi_version(void);
int mg_site_size(void);

mg_ctx *mg_create(int nthreads, const char *tmp_dir);
void mg_destroy(mg_ctx *c);

/* The four thresholds are compared with integers read from the input; keep them within +-10^18. */
void mg_set_options(mg_ctx *c, int64_t min_identity, int64_t min_mapq, int discard_multimapped, int cg_only,
                    int do_gcall, int64_t phred_min, int64_t cov_threshold);
/* 1: the GFA must be valid UTF-8 (what Python's open() accepts in a UTF-8 locale); 0: ASCII only. */
void mg_set_text_encoding(mg_ctx *c, int utf8);
/* Testing aids: sizes of alignment chunks (bytes), coordinate buckets (bits), reduce passes (bytes); 0 = automatic. */
void mg_set_tuning(mg_ctx *c, uint64_t chunk_size, int bucket_bits, uint64_t pass_bytes);
void mg_set_hugepages(int on);
void mg_set_survey(mg_ctx *c, int on);

/* The phases, in this order. */
int mg_load_gfa(mg_ctx *c, const char *path);
int mg_load_replacements(mg_ctx *c, const char *path); /* 0 applied, 1 not the plain layout, else an error code */
int mg_set_replacements(mg_ctx *c, const uint32_t *from, const uint32_t *to, uint64_t n);
int mg_map(mg_ctx *c, const char *gaf_path);
int mg_reduce_g(mg_ctx *c, const double *phred_prob);  /* phred_prob[q]: error probability of quality character q */
uint64_t mg_bucket_records(mg_ctx *c, uint32_t bucket, const mg_site **out);
int mg_reduce_m(mg_ctx *c, const char *out_path, const uint64_t *excl, uint64_t nexcl,
                const uint32_t *ratio_off, const char *ratio_blob, uint32_t ratio_max, mg_ratio_cb cb,
                uint64_t *nlines);

const char *mg_errmsg(mg_ctx *c);
int mg_errcode(mg_ctx *c);
void mg_cancel(mg_ctx *c);
uint32_t mg_nbuckets(mg_ctx *c);
uint32_t mg_max_id(mg_ctx *c);

/*
 * out[0..23]: 0 records, 1 multi-mapped, 2 low confidence, 3 skipped, 4 read groups,
 * 5 methylation observations, 6 genotype observations, 7/8 bytes of temporary data for the two,
 * 9 segments, 10 bases, 11-14 wall seconds of graph load / map / genotype pile-up / methylation
 * table, 15 alignment chunks, 16-19 CPU seconds of the four phases, 20-23 of which in the kernel.
 */
void mg_stats(mg_ctx *c, double *out);
/* out[0..3]: records, multi-mapped, low confidence, skipped (exact integers for the report) */
void mg_counters(mg_ctx *c, uint64_t *out);

/* 1 if s[0..n) decodes as text: strict UTF-8 with text_utf8, otherwise ASCII only. */
int mg_text_ok(int text_utf8, const uint8_t *s, uint64_t n);

#endif
