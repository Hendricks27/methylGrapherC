/*
 * pyio.c -- files read and written the way the Python code does it in text mode.
 */
#define _GNU_SOURCE
#include "pyio.h"

#include <errno.h>
#include <fcntl.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include "util.h"

enum {
    TEXT_CHUNK = 8192,        /* Python decodes a text file in pieces of this many bytes */
    COMPRESSED_BYTES = 1 << 16,
    FIRST_BUFFER = 1 << 20,
    WRITE_BUFFER = 1 << 18
};

/* ------------------------------------------------------------------------- */
/* reading                                                                    */
/* ------------------------------------------------------------------------- */

struct line_reader {
    char *path;
    int fd;
    int gz;
    z_stream zs;
    unsigned char *zin;
    int z_started;    /* compressed bytes have been given to zlib */
    int z_between;    /* a member has ended; the next one has not begun */
    int source_ended; /* the file itself has no more bytes */

    unsigned char *buf; /* buf[0 .. len): the bytes base .. base + len of the text */
    size_t cap, len;
    uint64_t base;
    uint64_t line_start; /* where the next line begins */
    uint64_t scan;       /* no line end between line_start and here */
    uint64_t checked;    /* the text is decoded up to here: a multiple of TEXT_CHUNK, or its end */
    unsigned carry;      /* bytes right before `checked` that begin a character not complete yet */
    int ended;           /* no more text will come */

    char *deferred;       /* an error of the gzip file that ended the text: reported after the lines before it */
    int deferred_inexact;

    int failed, unsupported, inexact;
    char *error;
};

static int fail(line_reader *r, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
static int fail(line_reader *r, const char *fmt, ...)
{
    char text[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(text, sizeof text, fmt, ap);
    va_end(ap);
    free(r->error);
    r->error = xasprintf("%s: %s", r->path, text);
    r->failed = 1;
    return -1;
}

/*
 * An error of the gzip file itself ends the text. Python raises it when it asks the file for more
 * text, which is after it has had every line of the text before the error: so it is reported
 * after these lines. `inexact`: Python does not get all of the text that is in the buffer now
 * (it loses what the failing call had decompressed, in pieces that depend on its version).
 */
static void defer(line_reader *r, int inexact, const char *fmt, ...) __attribute__((format(printf, 3, 4)));
static void defer(line_reader *r, int inexact, const char *fmt, ...)
{
    char text[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(text, sizeof text, fmt, ap);
    va_end(ap);
    free(r->deferred);
    r->deferred = xasprintf("%s: %s", r->path, text);
    r->deferred_inexact = inexact;
    r->ended = 1;
}

/*
 * Looks at s[0 .. n) as the UTF-8 decoder of Python does: 0 if a byte cannot be part of UTF-8
 * text; otherwise 1 and *done = the bytes of the complete characters (what follows, at most
 * three bytes, is the beginning of a character that more bytes may complete).
 */
static int utf8_scan(const unsigned char *s, size_t n, size_t *done)
{
    size_t i = 0;
    while (i < n) {
        const unsigned char b = s[i];
        if (b < 0x80) {
            i++;
            while (n - i >= 8) { /* a run of ASCII, eight bytes at a time */
                uint64_t w;
                memcpy(&w, s + i, 8);
                if (w & 0x8080808080808080ull) break;
                i += 8;
            }
            continue;
        }
        unsigned need;
        unsigned char lo = 0x80, hi = 0xBF;
        if (b >= 0xC2 && b <= 0xDF) need = 1;
        else if (b == 0xE0) { need = 2; lo = 0xA0; }
        else if (b == 0xED) { need = 2; hi = 0x9F; }
        else if (b >= 0xE1 && b <= 0xEF) need = 2;
        else if (b == 0xF0) { need = 3; lo = 0x90; }
        else if (b >= 0xF1 && b <= 0xF3) need = 3;
        else if (b == 0xF4) { need = 3; hi = 0x8F; }
        else return 0;
        const size_t have = n - i - 1; /* bytes after the first one */
        if (have >= 1 && (s[i + 1] < lo || s[i + 1] > hi)) return 0;
        for (unsigned k = 2; k <= need && k <= have; k++)
            if ((s[i + k] & 0xC0) != 0x80) return 0;
        if (have < need) break;
        i += need + 1;
    }
    *done = i;
    return 1;
}

line_reader *lr_open(const char *path, int gzip)
{
    const int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return NULL;
    struct stat st;
    if (fstat(fd, &st) == 0 && S_ISDIR(st.st_mode)) {
        close(fd);
        errno = EISDIR;
        return NULL;
    }
    line_reader *r = xmalloc(sizeof *r);
    memset(r, 0, sizeof *r);
    r->path = xstrdup(path);
    r->fd = fd;
    r->gz = gzip;
    r->cap = FIRST_BUFFER;
    r->buf = xmalloc(r->cap);
    if (gzip) {
        r->zin = xmalloc(COMPRESSED_BYTES);
        if (inflateInit2(&r->zs, 16 + MAX_WBITS) != Z_OK) die("cannot set up the gzip reader");
    }
    return r;
}

void lr_close(line_reader *r)
{
    if (!r) return;
    if (r->gz) inflateEnd(&r->zs);
    close(r->fd);
    free(r->zin);
    free(r->buf);
    free(r->path);
    free(r->error);
    free(r->deferred);
    free(r);
}

const char *lr_error(const line_reader *r)
{
    return r->error ? r->error : "";
}

int lr_unsupported(const line_reader *r)
{
    return r->unsupported;
}

int lr_inexact(const line_reader *r)
{
    return r->inexact;
}

static ssize_t read_some(int fd, void *to, size_t n)
{
    ssize_t got;
    do got = read(fd, to, n);
    while (got < 0 && errno == EINTR);
    return got;
}

/*
 * Whether Python gets, before the error that zlib found, all of the text that zlib gave before
 * it: so it is with what the gzip module of Python checks itself, between the members of the file
 * (the header of a member, and the check sum and the length after its data). An error inside the
 * compressed data is raised by a call that had decompressed some text already, which is lost.
 */
static int zlib_error_is_between_members(const char *why)
{
    static const char *const known[] = {"incorrect header check", "unknown compression method",
                                        "incorrect data check", "incorrect length check"};
    for (size_t i = 0; i < sizeof known / sizeof known[0]; i++)
        if (strcmp(why, known[i]) == 0) return 1;
    return 0;
}

/* More of the gzip file's text into buf[len ..): at least a byte, unless the text has ended. */
static int fill_gzip(line_reader *r)
{
    z_stream *z = &r->zs;
    size_t room = r->cap - r->len;
    if (room > (1u << 30)) room = 1u << 30;
    z->next_out = r->buf + r->len;
    z->avail_out = (uInt)room;
    while (z->avail_out == room) {
        if (z->avail_in == 0 && !r->source_ended) {
            const ssize_t got = read_some(r->fd, r->zin, COMPRESSED_BYTES);
            if (got < 0) {
                defer(r, 1, "cannot read: %s", strerror(errno));
                break;
            }
            if (got == 0) r->source_ended = 1;
            z->next_in = r->zin;
            z->avail_in = (uInt)got;
        }
        if (r->z_between) {
            /* after a member: zero bytes are padding, anything else begins another member */
            while (z->avail_in && *z->next_in == 0) { z->next_in++; z->avail_in--; }
            if (z->avail_in == 0) {
                if (!r->source_ended) continue;
                r->ended = 1;
                break;
            }
            if (inflateReset(z) != Z_OK) die("cannot set up the gzip reader");
            r->z_between = 0;
        }
        if (z->avail_in == 0 && !r->z_started) { /* an empty file is an empty text */
            r->ended = 1;
            break;
        }
        r->z_started = 1;
        /* without more of the file, zlib may still have text that did not fit in the last time */
        const int rc = inflate(z, Z_NO_FLUSH);
        if (rc == Z_STREAM_END) r->z_between = 1;
        else if (rc != Z_OK && rc != Z_BUF_ERROR) {
            const char *why = z->msg ? z->msg : "the data cannot be decompressed";
            /* the gzip module of Python does not look at these two things in the header of a member */
            if (strcmp(why, "header crc mismatch") == 0 || strcmp(why, "unknown header flags set") == 0) r->unsupported = 1;
            defer(r, !zlib_error_is_between_members(why), "not a gzip file that can be read (%s)", why);
            break;
        } else if (z->avail_in == 0 && r->source_ended && z->avail_out == room) {
            defer(r, 0, "Compressed file ended before the end-of-stream marker was reached");
            break;
        }
    }
    r->len += room - z->avail_out;
    return 0;
}

/* More text into the buffer; sets `ended` when there is none. */
static int fill(line_reader *r)
{
    const size_t used = (size_t)(r->line_start - r->base);
    if (used) { /* what is before the current line is not needed any more */
        memmove(r->buf, r->buf + used, r->len - used);
        r->len -= used;
        r->base += used;
    }
    if (r->cap - r->len < r->cap / 2) {
        r->cap *= 2;
        r->buf = xrealloc(r->buf, r->cap);
    }
    if (r->gz) return fill_gzip(r);
    const ssize_t got = read_some(r->fd, r->buf + r->len, r->cap - r->len);
    if (got < 0) return fail(r, "cannot read: %s", strerror(errno));
    if (got == 0) r->ended = 1;
    r->len += (size_t)got;
    return 0;
}

/* Decodes the text up to `to`, which is the end of a piece or of the text. */
static int decode_to(line_reader *r, uint64_t to)
{
    const uint64_t have = r->base + r->len;
    while (r->checked < to) {
        uint64_t end = (r->checked / TEXT_CHUNK + 1) * TEXT_CHUNK;
        if (end > have) end = have;
        const uint64_t from = r->checked - r->carry;
        size_t done;
        if (!utf8_scan(r->buf + (from - r->base), (size_t)(end - from), &done)) {
            r->inexact = r->gz; /* the pieces in which Python decodes a compressed file depend on its version */
            return fail(r, "the text is not UTF-8 (Python: UnicodeDecodeError)");
        }
        r->carry = (unsigned)(end - from - done);
        r->checked = end;
    }
    return 0;
}

int lr_next(line_reader *r, const unsigned char **line, size_t *n, int *terminated)
{
    if (r->failed) return -1;
    for (;;) {
        const unsigned char *from = r->buf + (r->scan - r->base);
        const size_t rest = (size_t)(r->base + r->len - r->scan);
        const unsigned char *nl = rest ? memchr(from, '\n', rest) : NULL;
        const unsigned char *cr = rest ? memchr(from, '\r', nl ? (size_t)(nl - from) : rest) : NULL;
        const unsigned char *t = cr ? cr : nl;
        if (!t) {
            r->scan = r->base + r->len;
            if (r->ended) break;
            if (fill(r) < 0) return -1;
            continue;
        }
        const uint64_t at = r->base + (uint64_t)(t - r->buf);
        const int is_cr = *t == '\r';
        if (is_cr && at + 1 == r->base + r->len) {
            if (!r->ended) {
                r->scan = at; /* "\r" or "\r\n"? */
                if (fill(r) < 0) return -1;
                continue;
            }
            if (r->deferred) { /* Python asks for what follows the "\r", and that is the error */
                r->scan = at;
                break;
            }
        }
        const unsigned width = (is_cr && at + 1 < r->base + r->len && t[1] == '\n') ? 2 : 1;
        /* Python has the line when the piece with its end is decoded. A "\r" it keeps back for as
           long as that is the last character that it has decoded (the end of a piece, or only the
           beginning of a character behind it): it then decodes the next piece first. */
        uint64_t need = (at / TEXT_CHUNK + 1) * TEXT_CHUNK;
        int text_ends = 0;
        for (;;) {
            while (r->base + r->len < need && !r->ended)
                if (fill(r) < 0) return -1;
            const uint64_t have = r->base + r->len;
            if (decode_to(r, need < have ? need : have) < 0) return -1;
            if (!is_cr || r->checked - r->carry != at + 1) break;
            if (r->ended && r->checked == have) {
                text_ends = 1;
                break;
            }
            need += TEXT_CHUNK;
        }
        if (text_ends && r->deferred) { /* Python asks for what follows the "\r", and that is the error */
            r->scan = at;
            break;
        }
        if (text_ends && r->carry) /* the text ends inside a character: Python does not get this line */
            return fail(r, "the text is not UTF-8: it ends inside a character (Python: UnicodeDecodeError)");
        *line = r->buf + (r->line_start - r->base);
        *n = (size_t)(at - r->line_start);
        *terminated = 1;
        r->line_start = r->scan = at + width;
        return 1;
    }
    /* the end of the text */
    const uint64_t end = r->base + r->len;
    if (decode_to(r, end) < 0) return -1;
    if (r->deferred) { /* a last line without a line end is not a line for Python: it asks for more */
        free(r->error);
        r->error = r->deferred;
        r->deferred = NULL;
        r->inexact = r->deferred_inexact;
        r->failed = 1;
        return -1;
    }
    if (r->carry) return fail(r, "the text is not UTF-8: it ends inside a character (Python: UnicodeDecodeError)");
    if (r->line_start == end) return 0;
    *line = r->buf + (r->line_start - r->base);
    *n = (size_t)(end - r->line_start);
    *terminated = 0;
    r->line_start = r->scan = end;
    return 1;
}

line_reader *lr_must_open(const char *path, int gzip)
{
    line_reader *r = lr_open(path, gzip);
    if (!r) die("cannot open %s: %s", path, strerror(errno));
    return r;
}

int lr_must_next(line_reader *r, const unsigned char **line, size_t *n, int *terminated)
{
    const int rc = lr_next(r, line, n, terminated);
    if (rc < 0) {
        if (r->unsupported) unsupported("%s", r->error);
        die("%s", r->error);
    }
    return rc;
}

int name_is_gzip(const char *path)
{
    static const char *const suffix[] = {".gz", ".gzip", ".GZ", ".GZIP"};
    const size_t n = strlen(path);
    for (size_t i = 0; i < sizeof suffix / sizeof suffix[0]; i++) {
        const size_t k = strlen(suffix[i]);
        if (n >= k && memcmp(path + n - k, suffix[i], k) == 0) return 1;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* writing                                                                    */
/* ------------------------------------------------------------------------- */

struct text_writer {
    int fd;
    int gz;
    unsigned char *pending; /* text not handed on yet */
    size_t npending;
    z_stream zs;
    unsigned char *zout;
};

static int write_all(int fd, const unsigned char *data, size_t n)
{
    while (n) {
        const ssize_t put = write(fd, data, n);
        if (put < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        data += put;
        n -= (size_t)put;
    }
    return 0;
}

text_writer *tw_open(const char *path, int gzip)
{
    const int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
    if (fd < 0) return NULL;
    text_writer *w = xmalloc(sizeof *w);
    memset(w, 0, sizeof *w);
    w->fd = fd;
    w->gz = gzip;
    w->pending = xmalloc(WRITE_BUFFER);
    if (gzip) {
        w->zout = xmalloc(WRITE_BUFFER);
        if (deflateInit2(&w->zs, 9, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK)
            die("cannot set up the gzip writer");
    }
    return w;
}

/* Hands the pending text on; `finish` ends a gzip file. */
static int tw_flush(text_writer *w, int finish)
{
    if (!w->gz) {
        const int rc = write_all(w->fd, w->pending, w->npending);
        w->npending = 0;
        return rc;
    }
    z_stream *z = &w->zs;
    z->next_in = w->pending;
    z->avail_in = (uInt)w->npending;
    w->npending = 0;
    for (;;) {
        z->next_out = w->zout;
        z->avail_out = WRITE_BUFFER;
        const int rc = deflate(z, finish ? Z_FINISH : Z_NO_FLUSH);
        if (rc == Z_STREAM_ERROR) { errno = EIO; return -1; }
        if (write_all(w->fd, w->zout, WRITE_BUFFER - z->avail_out) != 0) return -1;
        if (finish ? rc == Z_STREAM_END : (z->avail_in == 0 && z->avail_out != 0)) return 0;
    }
}

int tw_write(text_writer *w, const void *data, size_t n)
{
    const unsigned char *p = data;
    while (n) {
        size_t k = WRITE_BUFFER - w->npending;
        if (k > n) k = n;
        memcpy(w->pending + w->npending, p, k);
        w->npending += k;
        p += k;
        n -= k;
        if (w->npending == WRITE_BUFFER && tw_flush(w, 0) != 0) return -1;
    }
    return 0;
}

int tw_close(text_writer *w)
{
    int rc = tw_flush(w, 1);
    int saved = errno;
    if (w->gz) deflateEnd(&w->zs);
    if (close(w->fd) != 0 && rc == 0) { rc = -1; saved = errno; }
    free(w->pending);
    free(w->zout);
    free(w);
    errno = saved;
    return rc;
}

FILE *out_open(const char *path)
{
    FILE *f = fopen(path, "w");
    if (!f) die("cannot create %s: %s", path, strerror(errno));
    setvbuf(f, NULL, _IOFBF, WRITE_BUFFER);
    return f;
}

void out_close(FILE *f, const char *path)
{
    const int failed = ferror(f);
    if (fclose(f) != 0 || failed) die("cannot write %s: %s", path, failed ? "a write failed" : strerror(errno));
}
