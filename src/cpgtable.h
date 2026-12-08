/*
 * cpgtable.h -- the list of all CpG sites of a graph: utility.get_all_cpg_from_graph() with
 * utility.GFASimple, the last step of PrepareGenome (<prefix>.cpg.tsv).
 */
#ifndef MGC_CPGTABLE_H
#define MGC_CPGTABLE_H

/*
 * Reads the graph (as gzip if the name ends in ".gz") and writes one line for every CG inside a
 * segment ("C" lines) and one for every CG that a link puts together ("E" lines).
 */
void graph_cpg_table(const char *gfa_path, const char *out_path);

#endif
