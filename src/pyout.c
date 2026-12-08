/*
 * pyout.c -- a text file written through the two buffers of a Python file object.
 */
#define _GNU_SOURCE
#include "pyout.h"

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "pytext.h"
#include "util.h"

enum { TEXT_CHUNK = 8192 };

/* how the file object of the chosen CPython hands its bytes on (see pyout.h) */
enum { TEXT_ADD_THEN_OVER = 1, TEXT_ROOM_FIRST = 2, TEXT_LARGE_FIRST = 3 };
static int g_text_rule = TEXT_LARGE_FIRST;
static int g_full_is_written = 0; /* BufferedWriter of 3.13: as many bytes as the buffer has are not kept */
static int g_large_buffer = 0;    /* open() of 3.14: a buffer of 128 KiB to 8 MiB */

void ptf_set_python(int major, int minor, int micro)
{
    const int newest = micro < 0;
    if (major > 3) minor = 99;
    if (minor <= 7) g_text_rule = TEXT_ADD_THEN_OVER;
    else if (minor == 8) g_text_rule = newest || micro >= 9 ? TEXT_ROOM_FIRST : TEXT_ADD_THEN_OVER;
    else if (minor == 9) g_text_rule = newest || micro >= 3 ? TEXT_ROOM_FIRST : TEXT_ADD_THEN_OVER;
    else if (minor == 10) g_text_rule = TEXT_ROOM_FIRST;
    else if (minor == 11) g_text_rule = newest || micro >= 10 ? TEXT_LARGE_FIRST : TEXT_ROOM_FIRST;
    else if (minor == 12) g_text_rule = newest || micro >= 5 ? TEXT_LARGE_FIRST : TEXT_ROOM_FIRST;
    else g_text_rule = TEXT_LARGE_FIRST;
    g_full_is_written = minor >= 13;
    g_large_buffer = minor >= 14;
}

struct py_text_file {
    char *path;
    int fd;
    strbuf pending;        /* io.TextIOWrapper: text not given to the buffer below yet */
    unsigned char *buffer; /* io.BufferedWriter */
    size_t buffer_size, pos;
    py_text_file *next;
};

static py_text_file *g_open_files;

/* The size of the buffer that open() gives the file object of a descriptor: the block size the file system reports. */
static size_t buffer_size_of(int fd)
{
    struct stat st;
    const size_t default_size = g_large_buffer ? 128 * 1024 : 8192; /* io.DEFAULT_BUFFER_SIZE */
    size_t size = default_size;
    if (fstat(fd, &st) == 0 && st.st_blksize > 1) size = (size_t)st.st_blksize;
    if (g_large_buffer) {
        if (size > 8192 * 1024) size = 8192 * 1024;
        if (size < default_size) size = default_size;
    }
    return size;
}

int ptf_text_is_kept(int fd, size_t n)
{
    const size_t size = buffer_size_of(fd);
    return g_full_is_written ? n < size : n <= size;
}

py_text_file *ptf_open(const char *path)
{
    const int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
    if (fd < 0) die("cannot create %s: %s", path, strerror(errno));
    py_text_file *f = xmalloc(sizeof *f);
    memset(f, 0, sizeof *f);
    f->path = xstrdup(path);
    f->fd = fd;
    f->buffer_size = buffer_size_of(fd);
    f->buffer = xmalloc(f->buffer_size);
    f->next = g_open_files;
    g_open_files = f;
    return f;
}

/* One write() of the file descriptor; the number of bytes it took. */
static size_t raw_write(py_text_file *f, const unsigned char *data, size_t n)
{
    for (;;) {
        const ssize_t put = write(f->fd, data, n);
        if (put >= 0) return (size_t)put;
        if (errno != EINTR) die("cannot write to %s: %s", f->path, strerror(errno));
    }
}

static void buffer_flush(py_text_file *f)
{
    size_t done = 0;
    const size_t n = f->pos;
    f->pos = 0; /* first, so that an error here is not followed by a second attempt at exit */
    while (done < n) done += raw_write(f, f->buffer + done, n - done);
}

/* BufferedWriter.write() */
static void buffer_write(py_text_file *f, const unsigned char *data, size_t n)
{
    /* the least number of bytes that are written at once instead of being kept */
    const size_t direct = g_full_is_written ? f->buffer_size : f->buffer_size + 1;
    if (n <= f->buffer_size - f->pos && n < direct) {
        memcpy(f->buffer + f->pos, data, n);
        f->pos += n;
        return;
    }
    buffer_flush(f);
    size_t written = 0, remaining = n;
    while (remaining >= direct) {
        const size_t put = raw_write(f, data + written, remaining);
        written += put;
        remaining -= put;
    }
    if (remaining) memcpy(f->buffer, data + written, remaining);
    f->pos = remaining;
}

static void text_flush(py_text_file *f)
{
    const size_t n = f->pending.n;
    f->pending.n = 0;
    if (n) {
        /* buffer_write may end the program, which looks at `pending` again: work on a copy */
        unsigned char *copy = xmalloc(n);
        memcpy(copy, f->pending.s, n);
        buffer_write(f, copy, n);
        free(copy);
    }
}

void ptf_write(py_text_file *f, const void *text, size_t n)
{
    if (g_text_rule == TEXT_ROOM_FIRST) {
        if (f->pending.n + n > TEXT_CHUNK) text_flush(f);
    } else if (g_text_rule == TEXT_LARGE_FIRST) {
        if (n >= TEXT_CHUNK) text_flush(f);
    }
    sb_add(&f->pending, text, n);
    if (f->pending.n >= TEXT_CHUNK + (g_text_rule == TEXT_ADD_THEN_OVER)) text_flush(f);
}

void ptf_puts(py_text_file *f, const char *text)
{
    ptf_write(f, text, strlen(text));
}

void ptf_close(py_text_file *f)
{
    /* out of the list first: an error while closing ends the program */
    for (py_text_file **p = &g_open_files; *p; p = &(*p)->next)
        if (*p == f) { *p = f->next; break; }
    text_flush(f);
    buffer_flush(f);
    if (close(f->fd) != 0) die("cannot write to %s: %s", f->path, strerror(errno));
    sb_free(&f->pending);
    free(f->buffer);
    free(f->path);
    free(f);
}

void ptf_close_all(void)
{
    while (g_open_files) ptf_close(g_open_files);
}
