/*
 * mergecpg.h -- the MergeCpG command: utility.merge_graph_cytosines(), the two cytosines of
 * every CpG of the graph put together (<work_dir>/graph.cpg.tsv).
 */
#ifndef MGC_MERGECPG_H
#define MGC_MERGECPG_H

void merge_cpg(const char *index_prefix, const char *work_dir);

#endif
