/*
 * genotype.c -- the final genotype decision and the lines of genotype.info.txt.
 *
 * The kernel has done the pile-up and, for the sites that need it, the two likelihood products.
 * What remains is the end of merge_genotype_func() in mcall.py:
 *
 *     likelihoods = [l0, l1, 1 / 3]                 # homozygous reference, homozygous converted, heterozygous
 *     likelihoods[2] *= heterozygous_prob(ref_count + converted_count, ref_count)
 *     ls = sum(likelihoods)
 *     if ls == 0:
 *         ls = 1
 *     likelihoods = [l / ls for l in likelihoods]
 *     if likelihoods[1] > likelihoods[0] and likelihoods[1] > likelihoods[2]:
 *         report the site
 *
 * and the line "\t".join(map(str, [segment, position, ref, alleles, coverage, True] + likelihoods)).
 */
#include "genotype.h"

#include <stdlib.h>
#include <string.h>

#include "pynum.h"
#include "util.h"

/*
 * heterozygous_prob() depends on two small numbers that repeat all the time; remember the
 * recent ones.
 */
#define CACHE_SLOTS 8192
typedef struct {
    uint32_t n, k;
    int used;
    double value;
} het_entry;

static double heterozygous_prob_cached(het_entry *cache, uint32_t n, uint32_t k)
{
    het_entry *e = &cache[(n * 2654435761u + k * 40503u) % CACHE_SLOTS];
    if (!e->used || e->n != n || e->k != k) {
        e->value = py_heterozygous_prob(n, k);
        e->n = n;
        e->k = k;
        e->used = 1;
    }
    return e->value;
}

static char *put_number(char *w, uint64_t v)
{
    char tmp[24];
    int n = 0;
    do { tmp[n++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (n) *w++ = tmp[--n];
    return w;
}

genotype_result genotype_finish(mg_ctx *ctx, FILE *out, const char *out_path, int compensated_sum)
{
    genotype_result res = {NULL, 0};
    size_t cap = 0;
    het_entry *cache = xmalloc(sizeof(het_entry) * CACHE_SLOTS);
    memset(cache, 0, sizeof(het_entry) * CACHE_SLOTS);
    const double prior_heterozygous = 1.0 / 3.0; /* mcall.GENOTYPE_PRIOR_HETEROZYGOUS */
    char *text = NULL;
    size_t text_cap = 0;

    const uint32_t nbuckets = mg_nbuckets(ctx);
    for (uint32_t bucket = 0; bucket < nbuckets; bucket++) {
        const mg_site *sites;
        const uint64_t count = mg_bucket_records(ctx, bucket, &sites);
        if (!count) continue;
        if (count * 160 > text_cap) {
            text_cap = (size_t)count * 160;
            text = xrealloc(text, text_cap);
        }
        char *w = text;
        for (uint64_t i = 0; i < count; i++) {
            const mg_site *s = &sites[i];
            double l[3] = {0, 0, 0};
            if (s->kind == 2) {
                /* the sum of two 32-bit counts; the kernel refuses sites with 2^31 reads or more */
                const uint32_t covered = s->ref_count + s->conv_count;
                const double p_het = heterozygous_prob_cached(cache, covered, s->ref_count);
                l[0] = s->l0;
                l[1] = s->l1;
                l[2] = prior_heterozygous * p_het;
                double ls = py_sum3(l[0], l[1], l[2], compensated_sum);
                if (ls == 0) ls = 1;
                l[0] = l[0] / ls;
                l[1] = l[1] / ls;
                l[2] = l[2] / ls;
                if (!(l[1] > l[0] && l[1] > l[2])) continue;
            }
            w = put_number(w, s->seg_id);
            *w++ = '\t';
            w = put_number(w, s->seg_pos);
            *w++ = '\t';
            *w++ = s->ref;
            *w++ = '\t';
            *w++ = s->a0;
            if (s->kind != 0) { *w++ = '|'; *w++ = s->a1; }
            *w++ = '\t';
            w = put_number(w, s->combined);
            memcpy(w, "\tTrue", 5);
            w += 5;
            if (s->kind == 2) {
                for (int j = 0; j < 3; j++) {
                    *w++ = '\t';
                    w += py_float_repr(l[j], w);
                }
            } else {
                memcpy(w, "\t*\t*\t*", 6);
                w += 6;
            }
            *w++ = '\n';
            if (res.count == cap) {
                cap = cap ? cap * 2 : 4096;
                res.coordinates = xrealloc(res.coordinates, cap * sizeof(uint64_t));
            }
            res.coordinates[res.count++] = s->g;
        }
        if (w != text && fwrite(text, 1, (size_t)(w - text), out) != (size_t)(w - text))
            die("cannot write %s", out_path);
    }
    free(text);
    free(cache);
    return res;
}
