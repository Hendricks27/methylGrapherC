/*
 * methylcall.h -- the MethylCall command (mcall.mcall_main): <work_dir>/graph.methyl and, with
 * -genotyping_cytosine, <work_dir>/genotype.info.txt, from <work_dir>/alignment.gaf.
 *
 * This is what the mgcall program does. It writes the lines that methylGrapher writes with -t 1,
 * sorted, and declines input that it does not reproduce exactly before it writes anything.
 */
#ifndef MGC_METHYLCALL_H
#define MGC_METHYLCALL_H

typedef struct {
    const char *index_prefix; /* -index_prefix */
    const char *work_dir;     /* -work_dir */
    int discard_multimapped;  /* -discard_multimapped */
    int cg_only;              /* -cg_only */
    int genotyping;           /* -genotyping_cytosine */
    long long minimum_identity, minimum_mapq;
    long long threads;        /* -t */

    /*
     * Two options that methylGrapher does not have:
     *   -tmp_dir <dir>         where the temporary files go (default: the work directory)
     *   -python_version X.Y    the Python to follow where Pythons differ (default: 3.12), also as
     *                          X.Y.Z. MethylCall: from 3.12 on sum() of floats, with which the
     *                          genotype likelihoods are added up, is compensated. PrepareGenome:
     *                          how the report file is buffered (pyout.h).
     */
    const char *tmp_dir; /* NULL or "" for the work directory */
    int compensated_sum;
} methylcall_options;

void methylcall_main(const methylcall_options *o);

#endif
