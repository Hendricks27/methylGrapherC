/*
 * align.h -- alignments.py: the reads converted (fastq.c), aligned with vg giraffe, and the
 * alignments of the two converted graphs merged into <work_dir>/alignment.gaf.
 */
#ifndef MGC_ALIGN_H
#define MGC_ALIGN_H

/*
 * alignments.alignment_main(fq1, fq2, work_dir, index_prefix, compress=, thread=, directional=,
 * vg_path=): the Align command, and the first half of Main. fq2 is NULL for single-end reads.
 */
void alignment_main(const char *fq1, const char *fq2, const char *work_dir, const char *index_prefix, int compress,
                    long long thread, int directional, const char *vg_path);

/* the mergegaf command: alignment_merge_main(work_dir, worker_num=thread), then alignment_clenup(work_dir) */
void alignment_merge_command(const char *work_dir, long long thread);

#endif
