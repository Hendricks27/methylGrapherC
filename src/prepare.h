/*
 * prepare.h -- the PrepareGenome command of main.py.
 */
#ifndef MGC_PREPARE_H
#define MGC_PREPARE_H

typedef struct {
    const char *gfa;     /* -gfa */
    const char *prefix;  /* -prefix */
    const char *lambda;  /* -lp, or NULL */
    int trim;            /* -trim */
    const char *vg_path; /* as it is written into the command lines */
    long long threads;   /* written after "-t" of vg autoindex as it is */
} prepare_options;

/*
 * <prefix>.prepare.genome.report.txt, <prefix>.wl.gfa (the graph with the lambda genome),
 * <prefix>.wl.C2T.gfa and <prefix>.wl.G2A.gfa with their vg indexes,
 * <prefix>.wl.node.replacement.json and <prefix>.cpg.tsv.
 */
void prepare_genome(const prepare_options *o);

#endif
