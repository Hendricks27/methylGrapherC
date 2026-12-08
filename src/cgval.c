/*
 * cgval.c -- the CpG validation step (cytosine_CG_validation in mcall.py).
 *
 *     invalid = set()
 *     for line in genotype.info.txt:            # every genotyped cytosine
 *         segID, pos, *others = line.strip().split("\t")
 *         invalid.add((segID, int(pos)))
 *     for line in <index_prefix>.cpg.tsv:        # the two cytosines of each CpG
 *         cpgid, segid1, pos1, segid2, pos2, *others = line.strip().split("\t")
 *         c1 = (segid1, int(pos1)); c2 = (segid2, int(pos2))
 *         if c1 in invalid or c2 in invalid:
 *             invalid.add(c1); invalid.add(c2)
 *     graph.methyl.val = the lines of graph.methyl whose (segID, int(pos)) is not in invalid
 *     remove graph.methyl; rename graph.methyl.val to graph.methyl
 *
 * A key is a pair (text, integer). Two keys are equal when the texts are the same string and
 * the integers the same number. Here a text that is a plain number becomes that number and any
 * other text gets a number of its own, which keeps exactly that notion of "equal".
 */
#define _GNU_SOURCE
#include "cgval.h"

#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "pynum.h"
#include "util.h"

/* ------------------------------------------------------------------------- */
/* reading a text file line by line                                           */
/* ------------------------------------------------------------------------- */

typedef struct {
    int fd;
    const char *path;
    char *buf;
    size_t cap, len, pos;
    int eof;
} lines;

static void lines_open(lines *r, const char *path)
{
    r->fd = open(path, O_RDONLY);
    if (r->fd < 0) die("cannot open %s: %s", path, strerror(errno));
    r->path = path;
    r->cap = (size_t)4 << 20;
    r->buf = xmalloc(r->cap);
    r->len = r->pos = 0;
    r->eof = 0;
}

static void lines_close(lines *r)
{
    close(r->fd);
    free(r->buf);
}

/* The next line including its '\n' (the last line may lack one). Returns 0 at the end of the file. */
static int lines_next(lines *r, char **line, size_t *n)
{
    for (;;) {
        char *nl = memchr(r->buf + r->pos, '\n', r->len - r->pos);
        if (nl) {
            *line = r->buf + r->pos;
            *n = (size_t)(nl - *line) + 1;
            r->pos += *n;
            return 1;
        }
        if (r->eof) {
            if (r->pos == r->len) return 0;
            *line = r->buf + r->pos;
            *n = r->len - r->pos;
            r->pos = r->len;
            return 1;
        }
        if (r->pos) {
            memmove(r->buf, r->buf + r->pos, r->len - r->pos);
            r->len -= r->pos;
            r->pos = 0;
        }
        if (r->len == r->cap) {
            r->cap *= 2;
            r->buf = xrealloc(r->buf, r->cap);
        }
        ssize_t got;
        do { got = read(r->fd, r->buf + r->len, r->cap - r->len); } while (got < 0 && errno == EINTR);
        if (got < 0) die("cannot read %s: %s", r->path, strerror(errno));
        if (got == 0) r->eof = 1;
        r->len += (size_t)got;
    }
}

/* line.strip().split("\t"): start and length of up to `max` fields; returns the number of fields. */
static size_t strip_split(const char *line, size_t n, const char **field, size_t *field_len, size_t max)
{
    size_t a = 0, b = n;
    while (a < b && py_isspace((unsigned char)line[a])) a++;
    while (b > a && py_isspace((unsigned char)line[b - 1])) b--;
    size_t count = 0, start = a;
    for (size_t i = a; i <= b; i++) {
        if (i == b || line[i] == '\t') {
            if (count < max) { field[count] = line + start; field_len[count] = i - start; }
            count++;
            start = i + 1;
        }
    }
    return count;
}

/* ------------------------------------------------------------------------- */
/* texts that are not plain numbers: each distinct one gets a number           */
/* ------------------------------------------------------------------------- */

typedef struct {
    char *arena;
    size_t arena_len, arena_cap;
    uint64_t *slot; /* offset into arena + 1, 0 = empty; each entry: 4-byte length, bytes */
    size_t nslots, count;
} interner;

static uint64_t hash_bytes(const char *s, size_t n)
{
    uint64_t h = 1469598103934665603ull;
    for (size_t i = 0; i < n; i++) { h ^= (unsigned char)s[i]; h *= 1099511628211ull; }
    return h;
}

static uint64_t intern(interner *t, const char *s, size_t n)
{
    if (t->count * 2 >= t->nslots) {
        const size_t old_n = t->nslots;
        uint64_t *old = t->slot;
        t->nslots = old_n ? old_n * 2 : 1024;
        t->slot = xmalloc(t->nslots * sizeof(uint64_t));
        memset(t->slot, 0, t->nslots * sizeof(uint64_t));
        for (size_t i = 0; i < old_n; i++) {
            if (!old[i]) continue;
            uint32_t len;
            memcpy(&len, t->arena + old[i] - 1, 4);
            size_t j = hash_bytes(t->arena + old[i] - 1 + 4, len) & (t->nslots - 1);
            while (t->slot[j]) j = (j + 1) & (t->nslots - 1);
            t->slot[j] = old[i];
        }
        free(old);
    }
    size_t j = hash_bytes(s, n) & (t->nslots - 1);
    while (t->slot[j]) {
        uint32_t len;
        memcpy(&len, t->arena + t->slot[j] - 1, 4);
        if (len == n && memcmp(t->arena + t->slot[j] - 1 + 4, s, n) == 0) return t->slot[j];
        j = (j + 1) & (t->nslots - 1);
    }
    if (n > 0x7FFFFFFF) die("a field is too long");
    while (t->arena_len + 4 + n > t->arena_cap) {
        t->arena_cap = t->arena_cap ? t->arena_cap * 2 : 4096;
        t->arena = xrealloc(t->arena, t->arena_cap);
    }
    const uint32_t len = (uint32_t)n;
    memcpy(t->arena + t->arena_len, &len, 4);
    memcpy(t->arena + t->arena_len + 4, s, n);
    t->slot[j] = t->arena_len + 1;
    t->arena_len += 4 + n;
    t->count++;
    return t->slot[j];
}

/* ------------------------------------------------------------------------- */
/* keys and the set                                                           */
/* ------------------------------------------------------------------------- */

/*
 * a: the text. A plain number (digits, no leading zero, at most 18 of them) is itself; any other
 *    text is TEXT_TAG | its interned number.
 * b: the integer, or for one beyond 18 digits its interned canonical spelling, marked in a
 *    by BIG_TAG.
 */
#define TEXT_TAG ((uint64_t)1 << 63)
#define BIG_TAG ((uint64_t)1 << 62)
#define EMPTY UINT64_MAX

typedef struct { uint64_t a, b; } key;

typedef struct {
    key *slot;
    size_t nslots, count;
} keyset;

static inline size_t key_hash(key k, size_t mask)
{
    uint64_t h = k.a * 0x9E3779B97F4A7C15ull ^ (k.b + 0x7F4A7C15ull) * 0xC2B2AE3D27D4EB4Full;
    h ^= h >> 29;
    return (size_t)h & mask;
}

static void keyset_init(keyset *s, size_t nslots)
{
    s->nslots = nslots;
    s->count = 0;
    s->slot = xmalloc(nslots * sizeof(key));
    for (size_t i = 0; i < nslots; i++) s->slot[i].a = EMPTY;
}

static int keyset_has(const keyset *s, key k)
{
    size_t j = key_hash(k, s->nslots - 1);
    while (s->slot[j].a != EMPTY) {
        if (s->slot[j].a == k.a && s->slot[j].b == k.b) return 1;
        j = (j + 1) & (s->nslots - 1);
    }
    return 0;
}

static void keyset_add(keyset *s, key k)
{
    if (s->count * 2 >= s->nslots) {
        keyset bigger;
        keyset_init(&bigger, s->nslots * 2);
        for (size_t i = 0; i < s->nslots; i++)
            if (s->slot[i].a != EMPTY) keyset_add(&bigger, s->slot[i]);
        free(s->slot);
        *s = bigger;
    }
    size_t j = key_hash(k, s->nslots - 1);
    while (s->slot[j].a != EMPTY) {
        if (s->slot[j].a == k.a && s->slot[j].b == k.b) return;
        j = (j + 1) & (s->nslots - 1);
    }
    s->slot[j] = k;
    s->count++;
}

/* (text, int(number)) as a key; ends the program like Python's ValueError if the number is not one. */
static key make_key(interner *texts, const char *text, size_t text_len, const char *number, size_t number_len,
                    const char *path)
{
    key k;
    int plain = text_len >= 1 && text_len <= 18 && !(text_len > 1 && text[0] == '0');
    uint64_t v = 0;
    for (size_t i = 0; plain && i < text_len; i++) {
        if (text[i] < '0' || text[i] > '9') plain = 0;
        else v = v * 10 + (uint64_t)(text[i] - '0');
    }
    k.a = plain ? v : (TEXT_TAG | intern(texts, text, text_len));

    int64_t value;
    const int rc = py_parse_int(number, number_len, &value);
    if (rc == PY_INT_INVALID)
        die("%s: invalid literal for int() with base 10: '%.*s'", path, (int)(number_len > 60 ? 60 : number_len), number);
    if (rc == PY_INT_OK) {
        k.b = (uint64_t)value;
    } else {
        /* a number beyond 18 digits: only its identity matters, so keep its canonical spelling */
        char *canon = xmalloc(number_len + 2);
        size_t n = 0;
        if (value < 0) canon[n++] = '-';
        int leading = 1;
        for (size_t i = 0; i < number_len; i++) {
            const char c = number[i];
            if (c < '0' || c > '9') continue;
            if (leading && c == '0') continue;
            leading = 0;
            canon[n++] = c;
        }
        k.a |= BIG_TAG;
        k.b = intern(texts, canon, n);
        free(canon);
    }
    return k;
}

/* ------------------------------------------------------------------------- */

void cg_table_precheck(const char *index_prefix)
{
    char *path = xasprintf("%s.cpg.tsv", index_prefix);
    struct stat st;
    if (stat(path, &st) < 0) { free(path); return; }
    if (!S_ISREG(st.st_mode)) unsupported("%s is not a regular file", path);
    int fd = open(path, O_RDONLY);
    if (fd < 0) { free(path); return; }
    const size_t cap = (size_t)8 << 20;
    unsigned char *buf = xmalloc(cap);
    int cr_pending = 0;
    for (;;) {
        ssize_t got;
        do { got = read(fd, buf, cap); } while (got < 0 && errno == EINTR);
        if (got < 0) die("cannot read %s: %s", path, strerror(errno));
        if (got == 0) break;
        const size_t n = (size_t)got;
        if (cr_pending && buf[0] != '\n') unsupported("%s has a carriage return that is not part of a line end", path);
        cr_pending = 0;
        size_t i = 0;
        for (; i + 8 <= n; i += 8) {
            uint64_t w;
            memcpy(&w, buf + i, 8);
            if (w & 0x8080808080808080ull) unsupported("%s has text outside ASCII", path);
        }
        for (; i < n; i++)
            if (buf[i] >= 0x80) unsupported("%s has text outside ASCII", path);
        const unsigned char *p = buf, *e = buf + n;
        while ((p = memchr(p, '\r', (size_t)(e - p))) != NULL) {
            if (p + 1 == e) { cr_pending = 1; break; }
            if (p[1] != '\n') unsupported("%s has a carriage return that is not part of a line end", path);
            p++;
        }
    }
    close(fd);
    free(buf);
    free(path);
}

static void filter_table(const char *cpg_path, const char *genotype_path, const char *table_path, const char *filtered_path)
{
    const double started = wall_seconds();
    interner texts;
    memset(&texts, 0, sizeof texts);
    keyset invalid;
    keyset_init(&invalid, (size_t)1 << 16);
    const char *field[5];
    size_t field_len[5];
    char *line;
    size_t n;
    lines r;

    lines_open(&r, genotype_path);
    while (lines_next(&r, &line, &n)) {
        if (strip_split(line, n, field, field_len, 5) < 2)
            die("%s: a line has fewer than two fields", genotype_path);
        keyset_add(&invalid, make_key(&texts, field[0], field_len[0], field[1], field_len[1], genotype_path));
    }
    lines_close(&r);
    const size_t genotyped = invalid.count;

    lines_open(&r, cpg_path);
    while (lines_next(&r, &line, &n)) {
        if (strip_split(line, n, field, field_len, 5) < 5)
            die("%s: a line has fewer than five fields", cpg_path);
        const key c1 = make_key(&texts, field[1], field_len[1], field[2], field_len[2], cpg_path);
        const key c2 = make_key(&texts, field[3], field_len[3], field[4], field_len[4], cpg_path);
        if (keyset_has(&invalid, c1) || keyset_has(&invalid, c2)) {
            keyset_add(&invalid, c1);
            keyset_add(&invalid, c2);
        }
    }
    lines_close(&r);

    FILE *out = fopen(filtered_path, "w");
    if (!out) die("cannot create %s: %s", filtered_path, strerror(errno));
    static char out_buffer[1 << 20];
    setvbuf(out, out_buffer, _IOFBF, sizeof out_buffer);
    uint64_t kept = 0, dropped = 0;
    lines_open(&r, table_path);
    while (lines_next(&r, &line, &n)) {
        if (strip_split(line, n, field, field_len, 5) < 2)
            die("%s: a line has fewer than two fields", table_path);
        if (keyset_has(&invalid, make_key(&texts, field[0], field_len[0], field[1], field_len[1], table_path))) {
            dropped++;
        } else {
            if (fwrite(line, 1, n, out) != n) die("cannot write %s: %s", filtered_path, strerror(errno));
            kept++;
        }
    }
    lines_close(&r);
    if (fclose(out) != 0) die("cannot write %s: %s", filtered_path, strerror(errno));

    /* mv graph.methyl.val graph.methyl */
    if (remove(table_path) != 0) die("cannot remove %s: %s", table_path, strerror(errno));
    if (rename(filtered_path, table_path) != 0) die("cannot rename %s: %s", filtered_path, strerror(errno));
    logmsg("CpG validation: %llu genotyped cytosines, %llu lines removed from graph.methyl, %llu kept, in %.1fs",
           (unsigned long long)genotyped, (unsigned long long)dropped, (unsigned long long)kept, wall_seconds() - started);
    free(invalid.slot);
    free(texts.arena);
    free(texts.slot);
}

void cg_validation(const char *index_prefix, const char *work_dir)
{
    char *cpg_path = xasprintf("%s.cpg.tsv", index_prefix);
    char *genotype_path = xasprintf("%s/genotype.info.txt", work_dir);
    char *table_path = xasprintf("%s/graph.methyl", work_dir);
    char *filtered_path = xasprintf("%s/graph.methyl.val", work_dir);
    struct stat st;
    /* assert os.path.exists(...) */
    if (stat(cpg_path, &st) < 0) die("the CpG table %s is missing (it is written by PrepareGenome)", cpg_path);
    if (stat(table_path, &st) < 0) die("%s is missing", table_path);
    /* without genotype.info.txt nothing was genotyped and the table stays as it is */
    if (stat(genotype_path, &st) == 0) filter_table(cpg_path, genotype_path, table_path, filtered_path);
    free(cpg_path);
    free(genotype_path);
    free(table_path);
    free(filtered_path);
}
