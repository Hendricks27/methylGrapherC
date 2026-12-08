/*
 * fastq.c -- utility.fastq_converter() and utility.fastq_converter_worker_function().
 *
 * The Python program converts every file in a process of its own and does not look at how these
 * processes end: one that stops on an error leaves the reads it has written, and the run goes
 * on if the others counted the same number of reads. The same holds here, with one thread for
 * every file and a warning on the standard error for one that stopped.
 */
#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fastq.h"
#include "pyio.h"
#include "pytext.h"
#include "util.h"

typedef struct {
    const char *input;      /* input_fastq_fp */
    char *output;           /* output_fastq_fp */
    const char *conversion; /* conversion_str: "C2T" or "G2A" */
    long long split_num;
    int counted;            /* the worker got as far as read_counts.append() */
    unsigned long long reads;
    char *problem;          /* why it did not */
    int inexact;            /* 1: the Python program stops as well, but after another number of reads;
                               2: the Python program reads this file without a problem */
    pthread_t thread;
} conversion_job;

static void set_text(strbuf *b, span text)
{
    b->n = 0;
    sb_add(b, text.s, text.n);
}

/* newl = f"{original_qn1}_{conversion_str}_{reminder}_{seq}\n{converted_seq}\n+\n{phred}\n" */
static int write_read(text_writer *out, strbuf *record, const conversion_job *job, const strbuf *name, const strbuf *seq,
                      const strbuf *phred, long long reminder)
{
    /* original_query_name.split(' ', 1)[0] */
    const char *space = name->n ? memchr(name->s, ' ', name->n) : NULL;
    const size_t name_len = space ? (size_t)(space - name->s) : name->n;

    record->n = 0;
    sb_add(record, name->s, name_len);
    sb_printf(record, "_%s_%lld_", job->conversion, reminder);
    sb_add(record, seq->s, seq->n);
    sb_addc(record, '\n');
    /* seq.replace(conversion[0], conversion[1]) */
    const char from = job->conversion[0], to = job->conversion[2];
    sb_reserve(record, seq->n);
    for (size_t i = 0; i < seq->n; i++) record->s[record->n + i] = seq->s[i] == from ? to : seq->s[i];
    record->n += seq->n;
    sb_adds(record, "\n+\n");
    sb_add(record, phred->s, phred->n);
    sb_addc(record, '\n');
    return tw_write(out, record->s, record->n);
}

static void *convert_worker(void *arg)
{
    conversion_job *job = arg;
    line_reader *in = lr_open(job->input, name_is_gzip(job->input));
    if (!in) {
        job->problem = xasprintf("cannot open %s: %s", job->input, strerror(errno));
        return NULL;
    }
    text_writer *out = tw_open(job->output, name_is_gzip(job->output));
    if (!out) {
        job->problem = xasprintf("cannot create %s: %s", job->output, strerror(errno));
        lr_close(in);
        return NULL;
    }

    strbuf name = {NULL, 0, 0}, seq = {NULL, 0, 0}, phred = {NULL, 0, 0}, record = {NULL, 0, 0};
    unsigned long long i = 0; /* the number of the line, from 0 */
    const unsigned char *line;
    size_t n;
    int terminated, rc;
    while ((rc = lr_next(in, &line, &n, &terminated)) > 0) {
        const span text = span_strip(line, n);
        if (i % 4 == 0) {
            if (i != 0) {
                /* the read that ended with the line before */
                if (write_read(out, &record, job, &name, &seq, &phred, (long long)((i / 4) % (unsigned long long)job->split_num)) != 0)
                    goto cannot_write;
                name.n = seq.n = phred.n = 0;
            }
            if (!(n > 0 && line[0] == '@')) {
                job->problem = xasprintf("%s: line %llu: the name of a read does not begin with @ (Python: AssertionError)",
                                         job->input, i + 1);
                goto stopped;
            }
            set_text(&name, text);
        } else if (i % 4 == 1) {
            set_text(&seq, text);
        } else if (i % 4 == 2) {
            if (!span_is(text, "+")) {
                job->problem = xasprintf("%s: line %llu: the third line of a read is not a + (Python: AssertionError)",
                                         job->input, i + 1);
                goto stopped;
            }
        } else {
            set_text(&phred, text);
        }
        i++;
    }
    if (rc < 0) {
        job->problem = xstrdup(lr_error(in));
        /* The reads written by now are those of the Python program: it has had the same lines before
           the error. Not so in a compressed file with text that is not UTF-8 or with data that cannot
           be decompressed, which Python reads in pieces that depend on its version (lr_inexact). */
        job->inexact = lr_unsupported(in) ? 2 : lr_inexact(in) ? 1 : 0;
        goto stopped;
    }

    /* Edge case. The last read */
    if (write_read(out, &record, job, &name, &seq, &phred, 1) != 0) goto cannot_write;
    if (i == 0) {
        /* read_counts.append(int(i / 4) + 1), and no line ever gave i a value */
        job->problem = xasprintf("%s: the file is empty (Python: UnboundLocalError)", job->input);
        goto stopped;
    }
    job->reads = (i - 1) / 4 + 1;
    job->counted = 1;
    goto stopped;

cannot_write:
    job->problem = xasprintf("cannot write %s: %s", job->output, strerror(errno));
stopped:
    /* what was written stays, as the file that Python closes when the worker function is left */
    if (tw_close(out) != 0 && !job->problem) {
        job->problem = xasprintf("cannot write %s: %s", job->output, strerror(errno));
        job->counted = 0;
    }
    lr_close(in);
    sb_free(&name);
    sb_free(&seq);
    sb_free(&phred);
    sb_free(&record);
    return NULL;
}

void fastq_converter(const char *fq1, const char *fq2, const char *workdir, int compress, int directional, long long split_num)
{
    char *report_path = xasprintf("%s/report.txt", workdir);
    FILE *report_file_handle = fopen(report_path, "a");
    if (!report_file_handle) die("cannot open %s: %s", report_path, strerror(errno));

    static const char *const conversions[2] = {"C2T", "G2A"};
    const char *const fqs[2] = {fq1, fq2};
    conversion_job pool[4];
    int npool = 0;
    for (int read_count = 1; read_count <= 2; read_count++) {
        const char *fq = fqs[read_count - 1];
        if (!fq) continue;
        for (int c = 0; c < 2; c++) {
            if (directional && ((read_count == 1 && c == 1) || (read_count == 2 && c == 0))) continue;
            conversion_job *job = &pool[npool++];
            memset(job, 0, sizeof *job);
            job->input = fq;
            job->output = xasprintf("%s/%s.R%d.fastq%s", workdir, conversions[c], read_count, compress ? ".gz" : "");
            job->conversion = conversions[c];
            job->split_num = split_num;
        }
    }
    for (int p = 0; p < npool; p++)
        if (pthread_create(&pool[p].thread, NULL, convert_worker, &pool[p]) != 0) die("cannot start a thread");
    for (int p = 0; p < npool; p++) pthread_join(pool[p].thread, NULL);

    for (int p = 0; p < npool; p++)
        if (pool[p].inexact == 2) unsupported("%s", pool[p].problem);

    /* assert len(set(read_counts)) == 1 */
    int counted = 0, same = 1;
    unsigned long long reads = 0;
    const conversion_job *inexact = NULL;
    for (int p = 0; p < npool; p++) {
        conversion_job *job = &pool[p];
        if (job->inexact && !inexact) inexact = job;
        if (!job->counted) {
            logmsg("warning: the conversion of the reads into %s stopped (as in the Python program, the run goes on "
                   "if the other files have one number of reads): %s",
                   job->output, job->problem ? job->problem : "unknown reason");
            continue;
        }
        if (counted && job->reads != reads) same = 0;
        reads = job->reads;
        counted++;
    }
    if (!counted) die("no file of reads was converted to its end (Python: AssertionError)");
    if (!same) die("the files of reads do not have the same number of reads (Python: AssertionError)");
    if (inexact)
        unsupported("%s -- the Python program goes on with the reads it converted before that, and how many these "
                    "are in such a compressed file is not followed",
                    inexact->problem);

    fprintf(report_file_handle, "Total reads for R1: %llu\n", reads);
    if (fq2) fprintf(report_file_handle, "Total reads for R2: %llu\n\n", reads);
    const int failed = ferror(report_file_handle);
    if (fclose(report_file_handle) != 0 || failed) die("cannot write %s", report_path);

    for (int p = 0; p < npool; p++) {
        free(pool[p].output);
        free(pool[p].problem);
    }
    free(report_path);
}
