/*
 * gfaprep.h -- what PrepareGenome does with the graph itself: the lambda genome added
 * (gfa.add_lambda_genome_to_gfa), the two converted graphs (utility.gfa_converter, or
 * GraphicalFragmentAssemblyMemory.write_converted with -trim), and the table of SNV segments
 * that replace each other (get_replacement_SNV).
 */
#ifndef MGC_GFAPREP_H
#define MGC_GFAPREP_H

#include <stddef.h>
#include <stdint.h>

/*
 * gfa.add_lambda_genome_to_gfa(igfa, ogfa, lambda_ref): the graph copied line by line and,
 * with a lambda file, one more segment and one more walk for its sequence. Returns the name
 * (a number) of that segment; 0 when lambda_ref is NULL.
 */
int64_t gfa_add_lambda(const char *igfa, const char *ogfa, const char *lambda_ref);

/*
 * utility.gfa_converter(input_gfa, output_prefix, compress=False): <prefix>.C2T.gfa and
 * <prefix>.G2A.gfa, every segment sequence in capitals with C written as T (G as A).
 */
void gfa_convert(const char *input_gfa, const char *output_prefix);

/* GraphicalFragmentAssemblyMemory().parse(path, keep_link=True) */
typedef struct gfa_memory gfa_memory;
gfa_memory *gfa_memory_parse(const char *path);
void gfa_memory_free(gfa_memory *g);

/*
 * get_replacement_SNV(base1, base2): a dict {segment: the segment written in its place}.
 * Segments are numbered in the order of their first S line.
 */
typedef struct {
    uint32_t *target; /* for every segment: the segment that replaces it, or STRTAB_NONE */
    uint32_t *key;    /* the replaced segments, in the order the dict got them */
    size_t count, cap;
} gfa_replacement;

void gfa_memory_replacement(const gfa_memory *g, char base1, char base2, gfa_replacement *out);
void gfa_replacement_free(gfa_replacement *r);

/* write_converted(output, base1, base2, SNV_trim=True), `replacement` being that of the two bases */
void gfa_memory_write_converted(const gfa_memory *g, const char *output, char base1, char base2,
                                const gfa_replacement *replacement);

/* json.dump({"CT": ct, "GA": ga}, open(path, "w"), indent=4) */
void gfa_replacement_json(const gfa_memory *g, const char *path, const gfa_replacement *ct, const gfa_replacement *ga);

#endif
