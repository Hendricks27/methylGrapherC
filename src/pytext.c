/*
 * pytext.c -- text handled the way the Python code handles its strings.
 */
#define _GNU_SOURCE
#include "pytext.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>

#include "pynum.h"

/* ------------------------------------------------------------------------- */
/* a growing string                                                           */
/* ------------------------------------------------------------------------- */

void sb_reserve(strbuf *b, size_t extra)
{
    if (b->cap - b->n > extra) return; /* always room for a final 0 */
    size_t cap = b->cap ? b->cap : 64;
    while (cap - b->n <= extra) {
        if (cap > SIZE_MAX / 2) die("out of memory (a string of more than %zu bytes)", cap);
        cap *= 2;
    }
    b->s = xrealloc(b->s, cap);
    b->cap = cap;
}

void sb_add(strbuf *b, const void *data, size_t n)
{
    sb_reserve(b, n);
    if (n) memcpy(b->s + b->n, data, n);
    b->n += n;
}

void sb_adds(strbuf *b, const char *text)
{
    sb_add(b, text, strlen(text));
}

void sb_addc(strbuf *b, char c)
{
    sb_reserve(b, 1);
    b->s[b->n++] = c;
}

void sb_printf(strbuf *b, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    const int n = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (n < 0) die("cannot format a string");
    sb_reserve(b, (size_t)n);
    va_start(ap, fmt);
    vsnprintf(b->s + b->n, (size_t)n + 1, fmt, ap);
    va_end(ap);
    b->n += (size_t)n;
}

const char *sb_cstr(strbuf *b)
{
    sb_reserve(b, 0);
    b->s[b->n] = 0;
    return b->s;
}

void sb_free(strbuf *b)
{
    free(b->s);
    b->s = NULL;
    b->n = b->cap = 0;
}

/* ------------------------------------------------------------------------- */
/* split                                                                      */
/* ------------------------------------------------------------------------- */

static void fields_push(fields *out, const unsigned char *s, size_t n)
{
    if (out->n == out->cap) {
        out->cap = out->cap ? out->cap * 2 : 32;
        out->f = xrealloc(out->f, out->cap * sizeof(span));
    }
    out->f[out->n].s = s;
    out->f[out->n].n = n;
    out->n++;
}

void split_tabs(fields *out, const unsigned char *s, size_t n)
{
    out->n = 0;
    const unsigned char *const end = s + n;
    for (;;) {
        const unsigned char *tab = memchr(s, '\t', (size_t)(end - s));
        if (!tab) break;
        fields_push(out, s, (size_t)(tab - s));
        s = tab + 1;
    }
    fields_push(out, s, (size_t)(end - s));
}

void split_blank(fields *out, const unsigned char *s, size_t n)
{
    out->n = 0;
    size_t i = 0;
    while (i < n) {
        size_t k;
        while (i < n && (k = py_space_at(s + i, n - i)) != 0) i += k;
        if (i >= n) break;
        const size_t from = i;
        while (i < n && py_space_at(s + i, n - i) == 0) i++;
        fields_push(out, s + from, i - from);
    }
}

void fields_free(fields *f)
{
    free(f->f);
    f->f = NULL;
    f->n = f->cap = 0;
}

/* ------------------------------------------------------------------------- */
/* characters                                                                 */
/* ------------------------------------------------------------------------- */

size_t utf8_count(const unsigned char *s, size_t n)
{
    size_t count = 0;
    for (size_t i = 0; i < n; i++) count += (s[i] & 0xC0) != 0x80;
    return count;
}

size_t utf8_first(const unsigned char *s, size_t n)
{
    size_t k = 1;
    while (k < n && (s[k] & 0xC0) == 0x80) k++;
    return n ? k : 0;
}

size_t utf8_last(const unsigned char *s, size_t n)
{
    size_t k = 1;
    while (k < n && (s[n - k] & 0xC0) == 0x80) k++;
    return n ? k : 0;
}

int py_int_field(span text, const char *what, int64_t *value)
{
    if (!all_ascii(text.s, text.n))
        unsupported("%s is written with characters outside ASCII: %.*s", what, (int)(text.n > 200 ? 200 : text.n), (const char *)text.s);
    const int rc = py_parse_int((const char *)text.s, text.n, value);
    if (rc == PY_INT_HUGE)
        unsupported("%s is a number of more than 18 digits: %.*s", what, (int)(text.n > 200 ? 200 : text.n), (const char *)text.s);
    return rc == PY_INT_OK;
}

/* ------------------------------------------------------------------------- */
/* strings in the order of their first appearance                             */
/* ------------------------------------------------------------------------- */

static inline uint64_t hash_bytes(const unsigned char *s, size_t n)
{
    /* 8 bytes at a time, mixed with a multiply-xorshift round each; the length is part of the hash */
    uint64_t h = 0x9E3779B97F4A7C15ull ^ ((uint64_t)n * 0xFF51AFD7ED558CCDull);
    while (n >= 8) {
        uint64_t w;
        memcpy(&w, s, 8);
        h = (h ^ w) * 0xC4CEB9FE1A85EC53ull;
        h ^= h >> 29;
        s += 8;
        n -= 8;
    }
    if (n) {
        uint64_t w = 0;
        memcpy(&w, s, n);
        h = (h ^ w) * 0xC4CEB9FE1A85EC53ull;
        h ^= h >> 29;
    }
    h ^= h >> 32;
    h *= 0xD6E8FEB86659FD93ull;
    h ^= h >> 32;
    return h;
}

void strtab_init(strtab *t)
{
    memset(t, 0, sizeof *t);
    t->arena_cap = 1024; /* there from the start: the empty string can be the first entry */
    t->arena = xmalloc(t->arena_cap);
    t->cap = 16;
    t->start = xmalloc((t->cap + 1) * sizeof(uint64_t));
    t->start[0] = 0;
    t->nslots = 64;
    t->slot = xmalloc(t->nslots * sizeof(uint32_t));
    memset(t->slot, 0, t->nslots * sizeof(uint32_t));
}

void strtab_free(strtab *t)
{
    free(t->arena);
    free(t->start);
    free(t->slot);
    memset(t, 0, sizeof *t);
}

static void strtab_grow_slots(strtab *t)
{
    const size_t nslots = t->nslots * 2;
    uint32_t *slot = xmalloc(nslots * sizeof(uint32_t));
    memset(slot, 0, nslots * sizeof(uint32_t));
    for (size_t i = 0; i < t->count; i++) {
        const uint64_t at = t->start[i];
        size_t p = (size_t)(hash_bytes((const unsigned char *)t->arena + at, (size_t)(t->start[i + 1] - at)) & (nslots - 1));
        while (slot[p]) p = (p + 1) & (nslots - 1);
        slot[p] = (uint32_t)i + 1;
    }
    free(t->slot);
    t->slot = slot;
    t->nslots = nslots;
}

uint32_t strtab_find(const strtab *t, const void *key, size_t n)
{
    size_t p = (size_t)(hash_bytes(key, n) & (t->nslots - 1));
    for (;;) {
        const uint32_t v = t->slot[p];
        if (!v) return STRTAB_NONE;
        const uint64_t at = t->start[v - 1];
        if (t->start[v] - at == n && (n == 0 || memcmp(t->arena + at, key, n) == 0)) return v - 1;
        p = (p + 1) & (t->nslots - 1);
    }
}

uint32_t strtab_intern(strtab *t, const void *key, size_t n, int *added)
{
    size_t p = (size_t)(hash_bytes(key, n) & (t->nslots - 1));
    for (;;) {
        const uint32_t v = t->slot[p];
        if (!v) break;
        const uint64_t at = t->start[v - 1];
        if (t->start[v] - at == n && (n == 0 || memcmp(t->arena + at, key, n) == 0)) {
            if (added) *added = 0;
            return v - 1;
        }
        p = (p + 1) & (t->nslots - 1);
    }
    if (t->count >= UINT32_MAX - 2) unsupported("more than %u different names in one table", UINT32_MAX - 2);
    if (t->arena_len + n > t->arena_cap) {
        size_t cap = t->arena_cap;
        while (cap < t->arena_len + n) cap *= 2;
        t->arena = xrealloc(t->arena, cap);
        t->arena_cap = cap;
    }
    if (n) memcpy(t->arena + t->arena_len, key, n);
    t->arena_len += n;
    if (t->count == t->cap) {
        t->cap *= 2;
        t->start = xrealloc(t->start, (t->cap + 1) * sizeof(uint64_t));
    }
    const uint32_t id = (uint32_t)t->count++;
    t->start[t->count] = t->arena_len;
    t->slot[p] = id + 1;
    if (t->count * 2 > t->nslots) strtab_grow_slots(t);
    if (added) *added = 1;
    return id;
}

/* ------------------------------------------------------------------------- */
/* JSON and repr                                                              */
/* ------------------------------------------------------------------------- */

/* The code point at s (valid UTF-8) and its length in bytes. */
static unsigned code_point(const unsigned char *s, size_t n, size_t *len)
{
    const unsigned char b = s[0];
    if (b < 0x80 || n < 2) { *len = 1; return b; }
    if (b < 0xE0) { *len = 2; return ((unsigned)(b & 0x1F) << 6) | (unsigned)(s[1] & 0x3F); }
    if (b < 0xF0 && n >= 3) {
        *len = 3;
        return ((unsigned)(b & 0x0F) << 12) | ((unsigned)(s[1] & 0x3F) << 6) | (unsigned)(s[2] & 0x3F);
    }
    if (n >= 4) {
        *len = 4;
        return ((unsigned)(b & 0x07) << 18) | ((unsigned)(s[1] & 0x3F) << 12) | ((unsigned)(s[2] & 0x3F) << 6) |
               (unsigned)(s[3] & 0x3F);
    }
    *len = 1;
    return b;
}

void json_add_string(strbuf *out, const unsigned char *s, size_t n)
{
    sb_addc(out, '"');
    size_t i = 0;
    while (i < n) {
        size_t len;
        const unsigned cp = code_point(s + i, n - i, &len);
        i += len;
        switch (cp) {
        case '"': sb_adds(out, "\\\""); break;
        case '\\': sb_adds(out, "\\\\"); break;
        case '\n': sb_adds(out, "\\n"); break;
        case '\r': sb_adds(out, "\\r"); break;
        case '\t': sb_adds(out, "\\t"); break;
        case '\b': sb_adds(out, "\\b"); break;
        case '\f': sb_adds(out, "\\f"); break;
        default:
            if (cp >= 0x20 && cp <= 0x7E) sb_addc(out, (char)cp);
            else if (cp < 0x10000) sb_printf(out, "\\u%04x", cp);
            else {
                const unsigned v = cp - 0x10000;
                sb_printf(out, "\\u%04x\\u%04x", 0xD800 | ((v >> 10) & 0x3FF), 0xDC00 | (v & 0x3FF));
            }
        }
    }
    sb_addc(out, '"');
}

void py_stderr_add(strbuf *out, const unsigned char *s, size_t n)
{
    size_t i = 0;
    while (i < n) {
        const size_t len = utf8_char_length(s + i, n - i);
        if (len == 0) sb_printf(out, "\\udc%02x", s[i++]);
        else { sb_add(out, s + i, len); i += len; }
    }
}

void py_repr_add(strbuf *out, const unsigned char *s, size_t n)
{
    const char quote = (memchr(s, '\'', n) && !memchr(s, '"', n)) ? '"' : '\'';
    sb_addc(out, quote);
    size_t i = 0;
    while (i < n) {
        if (utf8_char_length(s + i, n - i) == 0) {
            /* a byte that is no text: in an argument, Python has it as the lone surrogate U+DC00 + byte */
            sb_printf(out, "\\udc%02x", s[i]);
            i++;
            continue;
        }
        size_t len;
        const unsigned cp = code_point(s + i, n - i, &len);
        if (cp == (unsigned)quote || cp == '\\') { sb_addc(out, '\\'); sb_addc(out, (char)cp); }
        else if (cp == '\n') sb_adds(out, "\\n");
        else if (cp == '\r') sb_adds(out, "\\r");
        else if (cp == '\t') sb_adds(out, "\\t");
        else if (cp < 0x20 || cp == 0x7F || (cp >= 0x80 && cp <= 0xA0) || cp == 0xAD) sb_printf(out, "\\x%02x", cp);
        else if (cp == 0x1680 || (cp >= 0x2000 && cp <= 0x200F) || (cp >= 0x2028 && cp <= 0x202F) ||
                 (cp >= 0x205F && cp <= 0x206F) || cp == 0x3000 || cp == 0xFEFF)
            sb_printf(out, "\\u%04x", cp); /* blanks and format characters: not printable for Python */
        else sb_add(out, s + i, len);
        i += len;
    }
    sb_addc(out, quote);
}
