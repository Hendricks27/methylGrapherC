/*
 * util.h -- messages, exits and small helpers shared by all sources.
 */
#ifndef MGC_UTIL_H
#define MGC_UTIL_H

#include <stddef.h>
#include <stdint.h>

/* The name of the program in messages and in the names of its temporary files. */
#ifndef PROGRAM_NAME
#define PROGRAM_NAME "methylGrapherC"
#endif

/*
 * How a run can end besides success (0):
 *   EXIT_ERROR        something went wrong: a file cannot be read or written, an option is
 *                     invalid, the input is something the Python program stops on (an exception
 *                     there ends it with 1 too).
 *   EXIT_UNSUPPORTED  the input is outside what this program reproduces exactly; methylGrapher's
 *                     Python program is the reference for such input. MethylCall declines before
 *                     it writes anything; the other steps may have written part of their output.
 */
#define EXIT_ERROR 1
#define EXIT_UNSUPPORTED 3

void logmsg(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
void die(const char *fmt, ...) __attribute__((format(printf, 1, 2), noreturn));
void unsupported(const char *fmt, ...) __attribute__((format(printf, 1, 2), noreturn));

/*
 * The sentence that unsupported() adds about the state of the output. MethylCall says that
 * nothing was written; the default says that the output of the step is incomplete.
 */
void set_unsupported_note(const char *note);

/* Something to do right before die() or unsupported() ends the program (NULL: nothing). */
void set_exit_hook(void (*hook)(void));

/*
 * The standard output, which is what print() writes to. Python keeps the text until the program
 * ends or starts one of its worker processes; out_pending() is the number of bytes printed
 * since such a point (see finish_standard_output() in main.c for what that decides).
 */
void out_write(const void *text, size_t n);
void out_printf(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
size_t out_pending(void);
/*
 * multiprocessing writes the text printed so far before it starts a process (and the program
 * ends there, with an OSError, if it cannot be written).
 */
void out_flush_before_workers(void);

void *xmalloc(size_t n);
void *xrealloc(void *p, size_t n);
char *xstrdup(const char *s);
/* printf into a newly allocated string */
char *xasprintf(const char *fmt, ...) __attribute__((format(printf, 1, 2)));

/* os.path.join(a, b) for a relative b */
char *path_join(const char *a, const char *b);

double wall_seconds(void);

/* Whitespace as Python's str.strip() sees it, for ASCII bytes. */
static inline int py_isspace(unsigned char c)
{
    return c == ' ' || (c >= '\t' && c <= '\r') || (c >= 0x1c && c <= 0x1f);
}

/*
 * text.strip() for UTF-8 text: moves *s and shortens *n past the whitespace at both ends,
 * including the blanks Unicode has outside ASCII (no-break space, em space, ...).
 */
void py_strip(const unsigned char **s, size_t *n);

/* 1 if s[0..n) is text that Python's strict UTF-8 decoder accepts. */
int utf8_valid(const unsigned char *s, size_t n);

/* Length in bytes of the character that starts at s[0] in s[0..n), or 0 if that is not UTF-8 text. */
size_t utf8_char_length(const unsigned char *s, size_t n);

/* Length in bytes of the whitespace character (as str.strip() and str.split() see it) at s[0..n), or 0. */
size_t py_space_at(const unsigned char *s, size_t n);

#endif
