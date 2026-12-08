/*
 * cgval.h -- the CpG validation step that follows MethylCall with -cg_only Y -genotyping_cytosine Y.
 */
#ifndef MGCALL_CGVAL_H
#define MGCALL_CGVAL_H

/*
 * Look through <index_prefix>.cpg.tsv before the run starts and end the program (unsupported)
 * if it holds text this program does not read exactly as Python would: bytes outside ASCII, or a
 * carriage return that is not part of a line end. A missing table is not reported here; like
 * the Python code, cg_validation() fails on it at the end of the run.
 */
void cg_table_precheck(const char *index_prefix);

/*
 * cytosine_CG_validation(index_prefix, work_dir) of mcall.py: remove from graph.methyl every
 * cytosine that was genotyped, and every cytosine that shares a CpG with a removed one.
 */
void cg_validation(const char *index_prefix, const char *work_dir);

#endif
