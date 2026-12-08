/*
 * fastq.h -- the reads converted in silico before they are aligned: utility.fastq_converter().
 */
#ifndef MGC_FASTQ_H
#define MGC_FASTQ_H

/*
 * fastq_converter(fq1, fq2, workdir, compress=, directional=, split_num=): writes
 * <workdir>/<C2T|G2A>.R<1|2>.fastq (with ".gz" if `compress`), in which every C of a read is a
 * T (every G an A) and the name of a read carries its original sequence and a number below
 * `split_num`, and adds the number of reads to <workdir>/report.txt. fq2 is NULL for
 * single-end reads.
 */
void fastq_converter(const char *fq1, const char *fq2, const char *workdir, int compress, int directional,
                     long long split_num);

#endif
