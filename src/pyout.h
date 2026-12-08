/*
 * pyout.h -- a text file written through the two buffers of a Python file object.
 *
 * PrepareGenome keeps its report file open for writing while the shell appends the output of
 * vg to the same file. What the Python program writes goes to the position of its own file
 * descriptor, which starts at 0, and it goes there when a buffer of the file object is handed
 * on; so the two texts overlay each other, and how depends on when Python writes how many
 * bytes. This is that file object: io.TextIOWrapper over io.BufferedWriter over the file
 * descriptor, as open(path, "w") makes it.
 *
 * When the two buffers hand their bytes on is not the same in every CPython:
 *
 *   TextIOWrapper.write(), with the text kept back so far ("pending") and its chunk size 8192
 *     up to 3.8.8, 3.9.0 to 3.9.2          the new text is added; pending is handed on when it is
 *                                          more than 8192 bytes
 *     3.8.9 on, 3.9.3 on, 3.10,            pending is handed on first when it would be more than
 *     3.11.0 to 3.11.9, 3.12.0 to 3.12.4   8192 bytes with the new text; the new text is added;
 *                                          pending is handed on when it is 8192 bytes or more
 *     3.11.10 on, 3.12.5 on, 3.13 on       pending is handed on first when the new text alone is
 *                                          8192 bytes or more; the new text is added; pending is
 *                                          handed on when it is 8192 bytes or more
 *   BufferedWriter.write(), with a buffer of N bytes
 *     up to 3.12                           bytes that fit in the free part of the buffer are put
 *                                          there; otherwise the buffer is written, then the new
 *                                          bytes if they are more than N, else they are kept
 *     3.13 on                              the same, but N bytes or more are never kept
 *   N
 *     up to 3.13                           the block size of the file (st_blksize)
 *     3.14 on                              the block size, at least 128 KiB and at most 8 MiB
 */
#ifndef MGC_PYOUT_H
#define MGC_PYOUT_H

#include <stddef.h>

typedef struct py_text_file py_text_file;

/*
 * The CPython release to follow: 3.12 is (3, 12, -1), 3.12.4 is (3, 12, 4); without a micro
 * version the last releases of that line are meant. Without a call it is the same as
 * (3, 12, -1).
 */
void ptf_set_python(int major, int minor, int micro);

/* open(path, "w"); the program ends if the file cannot be created */
py_text_file *ptf_open(const char *path);
/* f.write(text) */
void ptf_write(py_text_file *f, const void *text, size_t n);
void ptf_puts(py_text_file *f, const char *text);
/* f.close() */
void ptf_close(py_text_file *f);

/*
 * sys.stdout is such a file object too. Text of n bytes that was printed and is still kept
 * when the program ends is handed to the buffer of the file object of descriptor fd: 1 if it
 * stays in that buffer when it cannot be written, 0 if it is larger than the buffer, in which
 * case it is tried once and lost.
 */
int ptf_text_is_kept(int fd, size_t n);

/*
 * What Python does with files that are still open when it ends after an exception: their
 * buffers are written. Meant as the exit hook of util.h.
 */
void ptf_close_all(void);

#endif
