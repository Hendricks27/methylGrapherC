/*
 * util.c -- messages, exits and small helpers.
 */
#define _GNU_SOURCE
#include "util.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const char *g_unsupported_note = "the output of this step is incomplete";
static void (*g_exit_hook)(void);

void set_unsupported_note(const char *note)
{
    g_unsupported_note = note;
}

void set_exit_hook(void (*hook)(void))
{
    g_exit_hook = hook;
}

static void run_exit_hook(void)
{
    void (*hook)(void) = g_exit_hook;
    g_exit_hook = NULL; /* once, also when the hook itself ends in die() */
    if (hook) hook();
}

void logmsg(const char *fmt, ...)
{
    va_list ap;
    fputs("[" PROGRAM_NAME "] ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    fflush(stderr);
}

void die(const char *fmt, ...)
{
    va_list ap;
    fflush(stdout);
    fputs(PROGRAM_NAME ": error: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    run_exit_hook();
    exit(EXIT_ERROR);
}

void unsupported(const char *fmt, ...)
{
    va_list ap;
    fflush(stdout);
    fputs(PROGRAM_NAME ": not supported: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, "\n" PROGRAM_NAME ": this input is outside what " PROGRAM_NAME " reproduces exactly; %s. "
                    "methylGrapher's Python program is the reference for it.\n", g_unsupported_note);
    run_exit_hook();
    exit(EXIT_UNSUPPORTED);
}

static size_t g_out_pending;

void out_write(const void *text, size_t n)
{
    fwrite(text, 1, n, stdout);
    g_out_pending += n;
}

void out_printf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    const int n = vprintf(fmt, ap);
    va_end(ap);
    if (n > 0) g_out_pending += (size_t)n;
}

size_t out_pending(void)
{
    return g_out_pending;
}

void out_flush_before_workers(void)
{
    if (g_out_pending == 0) return;
    if (fflush(stdout) != 0 || ferror(stdout))
        die("cannot write to the standard output (Python: OSError where it starts its worker processes)");
    g_out_pending = 0;
}

void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory (requested %zu bytes)", n);
    return p;
}

void *xrealloc(void *p, size_t n)
{
    void *q = realloc(p, n ? n : 1);
    if (!q) die("out of memory (requested %zu bytes)", n);
    return q;
}

char *xstrdup(const char *s)
{
    size_t n = strlen(s) + 1;
    char *p = xmalloc(n);
    memcpy(p, s, n);
    return p;
}

char *xasprintf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    int n = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (n < 0) die("cannot format a string");
    char *p = xmalloc((size_t)n + 1);
    va_start(ap, fmt);
    vsnprintf(p, (size_t)n + 1, fmt, ap);
    va_end(ap);
    return p;
}

char *path_join(const char *a, const char *b)
{
    size_t n = strlen(a);
    if (n == 0) return xstrdup(b);
    if (a[n - 1] == '/') return xasprintf("%s%s", a, b);
    return xasprintf("%s/%s", a, b);
}

/* Length of a whitespace character (as Python's str.strip() sees it) at the start of s[0..n), or 0. */
static size_t space_at_start(const unsigned char *s, size_t n)
{
    if (n >= 1 && py_isspace(s[0])) return 1;
    if (n >= 2 && s[0] == 0xC2 && (s[1] == 0x85 || s[1] == 0xA0)) return 2; /* U+0085, U+00A0 */
    if (n >= 3 && (s[0] & 0xF0) == 0xE0 && (s[1] & 0xC0) == 0x80 && (s[2] & 0xC0) == 0x80) {
        const unsigned cp = ((unsigned)(s[0] & 0x0F) << 12) | ((unsigned)(s[1] & 0x3F) << 6) | (unsigned)(s[2] & 0x3F);
        if (cp == 0x1680 || (cp >= 0x2000 && cp <= 0x200A) || cp == 0x2028 || cp == 0x2029 || cp == 0x202F ||
            cp == 0x205F || cp == 0x3000)
            return 3;
    }
    return 0;
}

static size_t space_at_end(const unsigned char *s, size_t n)
{
    if (n >= 1 && py_isspace(s[n - 1])) return 1;
    if (n >= 2 && space_at_start(s + n - 2, 2) == 2) return 2;
    if (n >= 3 && space_at_start(s + n - 3, 3) == 3) return 3;
    return 0;
}

size_t py_space_at(const unsigned char *s, size_t n)
{
    return space_at_start(s, n);
}

void py_strip(const unsigned char **s, size_t *n)
{
    size_t k;
    while ((k = space_at_start(*s, *n)) != 0) { *s += k; *n -= k; }
    while ((k = space_at_end(*s, *n)) != 0) *n -= k;
}

size_t utf8_char_length(const unsigned char *s, size_t n)
{
    if (n == 0) return 0;
    const unsigned char b = s[0];
    if (b < 0x80) return 1;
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
    if (n <= need) return 0;
    if (s[1] < lo || s[1] > hi) return 0;
    for (unsigned k = 2; k <= need; k++)
        if ((s[k] & 0xC0) != 0x80) return 0;
    return need + 1;
}

int utf8_valid(const unsigned char *s, size_t n)
{
    size_t i = 0;
    while (i < n) {
        const size_t len = utf8_char_length(s + i, n - i);
        if (len == 0) return 0;
        i += len;
    }
    return 1;
}

double wall_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}
