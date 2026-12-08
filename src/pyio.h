/*
 * pyio.h -- files read and written the way the Python code does it in text mode.
 *
 * Reading: line by line as UTF-8, where "\n", "\r\n" and "\r" each end a line (universal
 * newlines), from a plain or a gzip file. Text that is not UTF-8 is an error at the point where
 * Python raises it: Python decodes a plain file in pieces of 8192 bytes and has a line only once
 * the piece with its end is decoded.
 *
 * Writing: plain, or gzip at level 9 as gzip.open(path, "wt").
 */
#ifndef MGC_PYIO_H
#define MGC_PYIO_H

#include <stddef.h>
#include <stdio.h>

typedef struct line_reader line_reader;

/* open(path) or gzip.open(path, "rt"); NULL with errno set if the file cannot be opened */
line_reader *lr_open(const char *path, int gzip);

/*
 * The next line.
 *    1  *line, *n: the line without its line end, valid until the next call;
 *       *terminated: 0 for a last line that has no line end, else 1
 *    0  the file has ended
 *   -1  an error where Python raises an exception too: lr_error() has the message;
 *       lr_unsupported() tells whether it is rather something this program does not follow.
 *       An error of a gzip file (cut off, a wrong check sum, something else after a member)
 *       comes, as in Python, after all lines of the text before it that have a line end.
 *       lr_inexact() tells whether the lines returned before the error may not be exactly those
 *       that Python gets: so it is in a compressed file with text that is not UTF-8 or with
 *       data that cannot be decompressed, which Python reads in pieces that depend on its version.
 */
int lr_next(line_reader *r, const unsigned char **line, size_t *n, int *terminated);
const char *lr_error(const line_reader *r);
int lr_unsupported(const line_reader *r);
int lr_inexact(const line_reader *r);

/* lr_open() that ends the program if the file cannot be opened */
line_reader *lr_must_open(const char *path, int gzip);

/* lr_next() that ends the program on an error */
int lr_must_next(line_reader *r, const unsigned char **line, size_t *n, int *terminated);

void lr_close(line_reader *r);

/* Whether the file name ends in .gz, .gzip, .GZ or .GZIP (utility.Utility.isGzip). */
int name_is_gzip(const char *path);

typedef struct text_writer text_writer;

/* open(path, "w") or gzip.open(path, "wt"); NULL with errno set if the file cannot be created */
text_writer *tw_open(const char *path, int gzip);
/* 0, or -1 with errno set */
int tw_write(text_writer *w, const void *data, size_t n);
/* Completes and closes the file; 0, or -1 with errno set. */
int tw_close(text_writer *w);


/*
 * A plain text file written from the main thread: open(path, "w"). The program ends if the
 * file cannot be created, or (out_close) could not be written. As with Python, what was
 * written reaches the file also if the program ends on an error before the file is closed.
 */
FILE *out_open(const char *path);
void out_close(FILE *f, const char *path);

#endif
