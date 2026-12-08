/*
 * genotype.h -- the final genotype decision and the lines of genotype.info.txt.
 */
#ifndef MGCALL_GENOTYPE_H
#define MGCALL_GENOTYPE_H

#include <stdint.h>
#include <stdio.h>

#include "kernel.h"

typedef struct {
    uint64_t *coordinates; /* graph coordinates of the reported sites, ascending */
    uint64_t count;        /* and their number, which is also the number of lines written */
} genotype_result;

/*
 * Go through the sites the kernel piled up (after mg_reduce_g), decide each one as
 * merge_genotype_func() of mcall.py does, and write the reported ones to `out`.
 * `compensated_sum` selects how the three likelihoods are added, see py_sum3().
 */
genotype_result genotype_finish(mg_ctx *ctx, FILE *out, const char *out_path, int compensated_sum);

#endif
