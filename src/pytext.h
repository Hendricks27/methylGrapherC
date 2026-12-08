/*
 * pytext.h -- text handled the way the Python code handles its strings: pieces of a line,
 * split(), a growing string, and a table of strings that remembers the order in which they
 * were first seen (a Python dict or set).
 *
 * All text is UTF-8. A "character" of Python is a code point here, which matters wherever the
 * Python code indexes a string or takes its len().
 */
#ifndef MGC_PYTEXT_H
#define MGC_PYTEXT_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* ---- a growing string of bytes ---------------------------------------------------------- */

typedef struct {
    char *s;
    size_t n, cap;
} strbuf;

void sb_reserve(strbuf *b, size_t extra);
void sb_add(strbuf *b, const void *data, size_t n);
void sb_adds(strbuf *b, const char *text);
void sb_addc(strbuf *b, char c);
void sb_printf(strbuf *b, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
/* the content as a C string (valid until the next change) */
const char *sb_cstr(strbuf *b);
void sb_free(strbuf *b);

/* ---- a piece of text inside some buffer -------------------------------------------------- */

typedef struct {
    const unsigned char *s;
    size_t n;
} span;

static inline int span_is(span a, const char *text)
{
    const size_t n = strlen(text);
    return a.n == n && memcmp(a.s, text, n) == 0;
}

static inline int span_eq(span a, span b) { return a.n == b.n && memcmp(a.s, b.s, a.n) == 0; }

static inline int span_starts(span a, const char *text)
{
    const size_t n = strlen(text);
    return a.n >= n && memcmp(a.s, text, n) == 0;
}

/* text.strip() */
static inline span span_strip(const unsigned char *s, size_t n);

typedef struct {
    span *f;
    size_t n, cap;
} fields;

/* text.split("\t"): always at least one field */
void split_tabs(fields *out, const unsigned char *s, size_t n);
/* text.split(): the pieces between runs of whitespace; none for blank text */
void split_blank(fields *out, const unsigned char *s, size_t n);
void fields_free(fields *f);

/* ---- characters --------------------------------------------------------------------------- */

/* len(text) */
size_t utf8_count(const unsigned char *s, size_t n);
/* number of bytes of the first character of non-empty text */
size_t utf8_first(const unsigned char *s, size_t n);
/* number of bytes of the last character of non-empty text */
size_t utf8_last(const unsigned char *s, size_t n);

static inline int all_ascii(const unsigned char *s, size_t n)
{
    for (size_t i = 0; i < n; i++)
        if (s[i] >= 0x80) return 0;
    return 1;
}

/*
 * int(text) for a piece of a line: 1 and *value, or 0 where Python raises ValueError. The
 * program declines (exit 3) a number that Python reads and this program does not: one written
 * with characters outside ASCII, or one beyond 18 digits. `what` names the number there.
 */
int py_int_field(span text, const char *what, int64_t *value);

/* ---- strings in the order of their first appearance --------------------------------------- */

/*
 * Every different string gets a number: 0 for the first one seen, 1 for the next, ... That is
 * the order in which a Python dict or set goes through its keys. What belongs to a key is kept
 * by the user in arrays indexed with that number.
 */
#define STRTAB_NONE UINT32_MAX

typedef struct {
    char *arena;      /* the keys, one after the other */
    size_t arena_len, arena_cap;
    uint64_t *start;  /* key i is arena[start[i] .. start[i + 1]) */
    size_t count, cap;
    uint32_t *slot;   /* hash table: number + 1, or 0 */
    size_t nslots;
} strtab;

void strtab_init(strtab *t);
/* The number of the key; a new key is added and *added set to 1 (to 0 otherwise). `added` may be NULL. */
uint32_t strtab_intern(strtab *t, const void *key, size_t n, int *added);
/* The number of the key, or STRTAB_NONE. */
uint32_t strtab_find(const strtab *t, const void *key, size_t n);
static inline span strtab_key(const strtab *t, uint32_t id)
{
    span k = {(const unsigned char *)t->arena + t->start[id], (size_t)(t->start[id + 1] - t->start[id])};
    return k;
}
void strtab_free(strtab *t);

/* ---- JSON --------------------------------------------------------------------------------- */

/* json.dumps(text): in quotes, everything outside printable ASCII escaped (ensure_ascii) */
void json_add_string(strbuf *out, const unsigned char *s, size_t n);

/*
 * repr(text) of Python: in single quotes unless it holds one and no double quote, with the
 * characters that are not printable for Python written as escapes. Bytes that are not UTF-8
 * text (in an argument of the program) are the lone surrogates U+DC80 to U+DCFF for Python,
 * and are written the way it prints them: \udc80 to \udcff.
 */
void py_repr_add(strbuf *out, const unsigned char *s, size_t n);

/*
 * The text as Python prints it on its standard error: as it is, except for bytes that are not
 * UTF-8 text (errors="backslashreplace" turns their lone surrogates into \udc80 to \udcff).
 */
void py_stderr_add(strbuf *out, const unsigned char *s, size_t n);

#include "util.h"

static inline span span_strip(const unsigned char *s, size_t n)
{
    span r;
    py_strip(&s, &n);
    r.s = s;
    r.n = n;
    return r;
}

#endif
