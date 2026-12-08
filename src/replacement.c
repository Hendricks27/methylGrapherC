/*
 * replacement.c -- the node replacement table through a complete JSON reader.
 *
 * PrepareGenome writes {"CT": {"12": "13", ...}, "GA": {...}} and the kernel reads that layout
 * itself (mg_load_replacements). Anything else that Python's json module would still turn into
 * a table comes here: strings with escapes, other values, repeated names. What the table means
 * is what alignment_parse_worker() in mcall.py makes of it:
 *
 *     raw = json.load(file)                       # a dict of dicts
 *     table = {}
 *     for group in raw.values():
 *         table.update(group)
 *
 * and a path node is looked up once in `table`. Only names that are plain segment ids can match
 * a node the kernel accepts; a target that is anything else leads nowhere.
 */
#define _GNU_SOURCE
#include "replacement.h"

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "pynum.h"
#include "util.h"

#define INVALID_ID 0xFFFFFFFFu
#define MAX_DEPTH 500

typedef struct {
    const uint8_t *p, *e;
    const char *path;
} reader;

typedef struct {
    uint8_t *name; /* decoded */
    size_t name_len;
    int usable;    /* an object, or something table.update() takes without effect: [] and "" */
    uint32_t *from, *to;
    size_t n, cap;
} group;

static void bad(const reader *r, const char *what) __attribute__((noreturn));
static void bad(const reader *r, const char *what)
{
    unsupported("%s is not a node replacement table Python's json module reads into one (%s)", r->path, what);
}

static void skip_ws(reader *r)
{
    while (r->p < r->e && (*r->p == ' ' || *r->p == '\t' || *r->p == '\n' || *r->p == '\r')) r->p++;
}

static int hex4(reader *r, unsigned *out)
{
    if (r->e - r->p < 4) return -1;
    unsigned v = 0;
    for (int i = 0; i < 4; i++) {
        const uint8_t c = r->p[i];
        unsigned d;
        if (c >= '0' && c <= '9') d = c - '0';
        else if (c >= 'a' && c <= 'f') d = c - 'a' + 10;
        else if (c >= 'A' && c <= 'F') d = c - 'A' + 10;
        else return -1;
        v = v * 16 + d;
    }
    r->p += 4;
    *out = v;
    return 0;
}

/* A growing byte string for decoded text; NULL to only check the syntax. */
typedef struct {
    uint8_t *d;
    size_t n, cap;
} bytes;

static void put(bytes *b, uint8_t c)
{
    if (!b) return;
    if (b->n == b->cap) {
        b->cap = b->cap ? b->cap * 2 : 32;
        b->d = xrealloc(b->d, b->cap);
    }
    b->d[b->n++] = c;
}

/* A code point as UTF-8 (a lone surrogate keeps its own three bytes, so it equals only itself). */
static void put_code_point(bytes *b, unsigned cp)
{
    if (cp < 0x80) {
        put(b, (uint8_t)cp);
    } else if (cp < 0x800) {
        put(b, (uint8_t)(0xC0 | (cp >> 6)));
        put(b, (uint8_t)(0x80 | (cp & 0x3F)));
    } else if (cp < 0x10000) {
        put(b, (uint8_t)(0xE0 | (cp >> 12)));
        put(b, (uint8_t)(0x80 | ((cp >> 6) & 0x3F)));
        put(b, (uint8_t)(0x80 | (cp & 0x3F)));
    } else {
        put(b, (uint8_t)(0xF0 | (cp >> 18)));
        put(b, (uint8_t)(0x80 | ((cp >> 12) & 0x3F)));
        put(b, (uint8_t)(0x80 | ((cp >> 6) & 0x3F)));
        put(b, (uint8_t)(0x80 | (cp & 0x3F)));
    }
}

/* A JSON string; the reader stands on the opening quote. */
static void parse_string(reader *r, bytes *out)
{
    r->p++;
    for (;;) {
        if (r->p == r->e) bad(r, "a string does not end");
        const uint8_t c = *r->p++;
        if (c == '"') return;
        if (c < 0x20) bad(r, "control character inside a string");
        if (c != '\\') { put(out, c); continue; }
        if (r->p == r->e) bad(r, "a string does not end");
        const uint8_t esc = *r->p++;
        switch (esc) {
        case '"': put(out, '"'); break;
        case '\\': put(out, '\\'); break;
        case '/': put(out, '/'); break;
        case 'b': put(out, '\b'); break;
        case 'f': put(out, '\f'); break;
        case 'n': put(out, '\n'); break;
        case 'r': put(out, '\r'); break;
        case 't': put(out, '\t'); break;
        case 'u': {
            unsigned cp;
            if (hex4(r, &cp) < 0) bad(r, "invalid \\u escape");
            if (cp >= 0xD800 && cp <= 0xDBFF && r->e - r->p >= 6 && r->p[0] == '\\' && r->p[1] == 'u') {
                /* a high surrogate followed by a low one is one character */
                reader look = *r;
                look.p += 2;
                unsigned low;
                if (hex4(&look, &low) == 0 && low >= 0xDC00 && low <= 0xDFFF) {
                    cp = 0x10000 + (((cp - 0xD800) << 10) | (low - 0xDC00));
                    r->p = look.p;
                }
            }
            put_code_point(out, cp);
            break;
        }
        default: bad(r, "invalid escape in a string");
        }
    }
}

static int literal(reader *r, const char *word)
{
    const size_t n = strlen(word);
    if ((size_t)(r->e - r->p) >= n && memcmp(r->p, word, n) == 0) { r->p += n; return 1; }
    return 0;
}

/* Any JSON value, checked and skipped. */
static void skip_value(reader *r, int depth)
{
    if (depth > MAX_DEPTH) bad(r, "nested too deeply");
    skip_ws(r);
    if (r->p == r->e) bad(r, "a value is missing");
    const uint8_t c = *r->p;
    if (c == '"') { parse_string(r, NULL); return; }
    if (c == '{') {
        r->p++;
        skip_ws(r);
        if (r->p < r->e && *r->p == '}') { r->p++; return; }
        for (;;) {
            skip_ws(r);
            if (r->p == r->e || *r->p != '"') bad(r, "a name is missing");
            parse_string(r, NULL);
            skip_ws(r);
            if (r->p == r->e || *r->p++ != ':') bad(r, "':' is missing");
            skip_value(r, depth + 1);
            skip_ws(r);
            if (r->p == r->e) bad(r, "an object does not end");
            if (*r->p == ',') { r->p++; continue; }
            if (*r->p == '}') { r->p++; return; }
            bad(r, "',' is missing");
        }
    }
    if (c == '[') {
        r->p++;
        skip_ws(r);
        if (r->p < r->e && *r->p == ']') { r->p++; return; }
        for (;;) {
            skip_value(r, depth + 1);
            skip_ws(r);
            if (r->p == r->e) bad(r, "a list does not end");
            if (*r->p == ',') { r->p++; continue; }
            if (*r->p == ']') { r->p++; return; }
            bad(r, "',' is missing");
        }
    }
    if (literal(r, "true") || literal(r, "false") || literal(r, "null") || literal(r, "NaN") ||
        literal(r, "Infinity") || literal(r, "-Infinity"))
        return;
    /* a number: -?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][-+]?[0-9]+)? */
    const uint8_t *p = r->p, *e = r->e;
    if (p < e && *p == '-') p++;
    if (p == e || *p < '0' || *p > '9') bad(r, "a value is missing");
    const uint8_t *digits = p;
    if (*p == '0') p++;
    else while (p < e && *p >= '0' && *p <= '9') p++;
    const size_t ndigits = (size_t)(p - digits);
    int is_integer = 1;
    if (p + 1 < e && *p == '.' && p[1] >= '0' && p[1] <= '9') {
        p++;
        while (p < e && *p >= '0' && *p <= '9') p++;
        is_integer = 0;
    }
    if (p < e && (*p == 'e' || *p == 'E')) {
        const uint8_t *q = p + 1;
        if (q < e && (*q == '+' || *q == '-')) q++;
        if (q < e && *q >= '0' && *q <= '9') {
            while (q < e && *q >= '0' && *q <= '9') q++;
            p = q;
            is_integer = 0;
        }
    }
    /* json turns an integer into a Python int, and that has a limit of digits (see pynum.h) */
    if (is_integer && py_int_digit_limit() && ndigits > (size_t)py_int_digit_limit())
        bad(r, "an integer of more than 4300 digits");
    r->p = p;
}

/* fastcall._plain_segment_id: a canonical decimal number below 2^32 - 2. */
static int plain_segment_id(const bytes *s, uint32_t *id)
{
    if (s->n == 0 || s->n > 10) return 0;
    if (s->n > 1 && s->d[0] == '0') return 0;
    uint64_t v = 0;
    for (size_t i = 0; i < s->n; i++) {
        if (s->d[i] < '0' || s->d[i] > '9') return 0;
        v = v * 10 + (uint64_t)(s->d[i] - '0');
    }
    if (v >= INVALID_ID - 1) return 0;
    *id = (uint32_t)v;
    return 1;
}

static uint8_t *read_file(const char *path, size_t *size)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) die("cannot open %s: %s", path, strerror(errno));
    size_t cap = 1 << 20, n = 0;
    uint8_t *buf = xmalloc(cap);
    for (;;) {
        if (n == cap) { cap *= 2; buf = xrealloc(buf, cap); }
        const ssize_t got = read(fd, buf + n, cap - n);
        if (got < 0) {
            if (errno == EINTR) continue;
            die("cannot read %s: %s", path, strerror(errno));
        }
        if (got == 0) break;
        n += (size_t)got;
    }
    close(fd);
    *size = n;
    return buf;
}

/* The members of a group, the reader standing after its '{': name and target of each entry. */
static void parse_group(reader *r, group *g)
{
    skip_ws(r);
    if (r->p < r->e && *r->p == '}') { r->p++; return; }
    for (;;) {
        skip_ws(r);
        if (r->p == r->e || *r->p != '"') bad(r, "a name is missing");
        bytes key = {NULL, 0, 0}, value = {NULL, 0, 0};
        parse_string(r, &key);
        skip_ws(r);
        if (r->p == r->e || *r->p++ != ':') bad(r, "':' is missing");
        skip_ws(r);
        uint32_t from, to = INVALID_ID;
        if (r->p < r->e && *r->p == '"') {
            parse_string(r, &value);
            if (!plain_segment_id(&value, &to)) to = INVALID_ID;
        } else {
            skip_value(r, 2); /* not a string: can never name a segment */
        }
        if (plain_segment_id(&key, &from)) {
            if (g->n == g->cap) {
                g->cap = g->cap ? g->cap * 2 : 1024;
                g->from = xrealloc(g->from, g->cap * sizeof(uint32_t));
                g->to = xrealloc(g->to, g->cap * sizeof(uint32_t));
            }
            g->from[g->n] = from;
            g->to[g->n] = to;
            g->n++;
        }
        free(key.d);
        free(value.d);
        skip_ws(r);
        if (r->p == r->e) bad(r, "an object does not end");
        if (*r->p == ',') { r->p++; continue; }
        if (*r->p == '}') { r->p++; return; }
        bad(r, "',' is missing");
    }
}

/* Whether value[0..n), a complete JSON value, is [] or "": what table.update() takes without any effect. */
static int empty_list_or_string(const uint8_t *value, size_t n)
{
    if (n == 2 && value[0] == '"') return 1;
    if (n < 2 || value[0] != '[' || value[n - 1] != ']') return 0;
    for (size_t i = 1; i + 1 < n; i++)
        if (value[i] != ' ' && value[i] != '\t' && value[i] != '\n' && value[i] != '\r') return 0;
    return 1;
}

void replacements_parse(const char *path, uint32_t **from_out, uint32_t **to_out, uint64_t *count)
{
    size_t size;
    uint8_t *buf = read_file(path, &size);
    reader r = {buf, buf + size, path};
    /* Python reads the file as text first */
    if (!mg_text_ok(1, buf, size)) bad(&r, "it is not valid UTF-8");

    group *groups = NULL;
    size_t ngroups = 0, capgroups = 0;

    skip_ws(&r);
    if (r.p == r.e || *r.p != '{') bad(&r, "it is not an object");
    r.p++;
    skip_ws(&r);
    if (r.p < r.e && *r.p == '}') {
        r.p++;
    } else for (;;) {
        skip_ws(&r);
        if (r.p == r.e || *r.p != '"') bad(&r, "a name is missing");
        bytes name = {NULL, 0, 0};
        parse_string(&r, &name);
        skip_ws(&r);
        if (r.p == r.e || *r.p++ != ':') bad(&r, "':' is missing");
        skip_ws(&r);

        /* a repeated name replaces the earlier group and keeps its place */
        group *g = NULL;
        for (size_t i = 0; i < ngroups; i++)
            if (groups[i].name_len == name.n && (name.n == 0 || memcmp(groups[i].name, name.d, name.n) == 0)) g = &groups[i];
        if (g) {
            g->n = 0;
            free(name.d);
        } else {
            if (ngroups == capgroups) {
                capgroups = capgroups ? capgroups * 2 : 8;
                groups = xrealloc(groups, capgroups * sizeof(group));
            }
            g = &groups[ngroups++];
            memset(g, 0, sizeof *g);
            g->name = name.d;
            g->name_len = name.n;
        }

        if (r.p < r.e && *r.p == '{') {
            r.p++;
            parse_group(&r, g);
            g->usable = 1;
        } else {
            /* Not an object. Only the last value given for a name counts, so this is judged at
               the end: table.update() does nothing for an empty list or an empty string, and
               fails (or takes a list of pairs, which is not followed here) for anything else. */
            const uint8_t *value = r.p;
            skip_value(&r, 1);
            g->usable = empty_list_or_string(value, (size_t)(r.p - value));
        }

        skip_ws(&r);
        if (r.p == r.e) bad(&r, "the object does not end");
        if (*r.p == ',') { r.p++; continue; }
        if (*r.p == '}') { r.p++; break; }
        bad(&r, "',' is missing");
    }
    skip_ws(&r);
    if (r.p != r.e) bad(&r, "text after the table");

    /* table.update(group) for each group in turn: a later entry for a name replaces an earlier one */
    size_t total = 0;
    for (size_t i = 0; i < ngroups; i++) {
        if (!groups[i].usable) bad(&r, "a group is not an object");
        total += groups[i].n;
    }
    uint32_t *from = xmalloc(total * sizeof(uint32_t)), *to = xmalloc(total * sizeof(uint32_t));
    size_t o = 0;
    for (size_t i = 0; i < ngroups; i++) {
        if (groups[i].n) {
            memcpy(from + o, groups[i].from, groups[i].n * sizeof(uint32_t));
            memcpy(to + o, groups[i].to, groups[i].n * sizeof(uint32_t));
        }
        o += groups[i].n;
        free(groups[i].name);
        free(groups[i].from);
        free(groups[i].to);
    }
    free(groups);
    free(buf);
    *from_out = from;
    *to_out = to;
    *count = total;
}

void replacements_load_general(mg_ctx *ctx, const char *path)
{
    uint32_t *from, *to;
    uint64_t count;
    replacements_parse(path, &from, &to, &count);
    const int rc = mg_set_replacements(ctx, from, to, count);
    free(from);
    free(to);
    if (rc) die("%s", mg_errmsg(ctx));
}
