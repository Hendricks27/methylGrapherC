/*
 * align.c -- alignments.py: the Align command.
 *
 *   alignment()             the converted reads aligned with vg giraffe to the two converted
 *                           graphs; every alignment goes to one of 1000 temporary files, chosen
 *                           by the number that the conversion of the reads put into its name
 *   tmp_gaf_processing()    the alignments of one temporary file put together read by read,
 *                           with one alignment kept for every end of a read
 *   alignment_merge_main()  the 1000 results written to alignment.gaf
 *   alignment_clenup()      the converted reads and the temporary files removed
 *
 * The Python program puts the temporary files together in `thread` worker processes and writes
 * the results in the order in which they arrive. Here they are written in the order of the
 * files, which is what the Python program does with one worker.
 */
#define _GNU_SOURCE
#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "align.h"
#include "fastq.h"
#include "pyio.h"
#include "pynum.h"
#include "pytext.h"
#include "sysexec.h"
#include "util.h"

#define TMP_ALIGNMENT_FILE_COUNT 1000 /* tmp_alignment_file_count */
#define TMP_FILE_BUFFER 65536

static const char *const conversion_types[2] = {"C2T", "G2A"};

/* os.path.exists() */
static int path_exists(const char *path)
{
    struct stat st;
    return stat(path, &st) == 0;
}

/*
 * text.rsplit("_", 3): the parts, of which there are 1 to 4. The name of a converted read is
 * <name>_<C2T or G2A>_<number of the temporary file>_<sequence>.
 */
static int rsplit_name(span text, span part[4])
{
    const unsigned char *cut[3];
    int ncut = 0;
    for (size_t i = text.n; i > 0 && ncut < 3; i--)
        if (text.s[i - 1] == '_') cut[ncut++] = text.s + i - 1;

    const unsigned char *begin = text.s;
    int nparts = 0;
    for (int k = ncut - 1; k >= 0; k--) {
        part[nparts].s = begin;
        part[nparts].n = (size_t)(cut[k] - begin);
        nparts++;
        begin = cut[k] + 1;
    }
    part[nparts].s = begin;
    part[nparts].n = (size_t)(text.s + text.n - begin);
    return nparts + 1;
}

/* ------------------------------------------------------------------------- */
/* the standard output of a command, line by line                             */
/* ------------------------------------------------------------------------- */

typedef struct {
    int fd;
    unsigned char *buf;
    size_t cap, start, scanned, end;
    int eof;
} pipe_lines;

/*
 * `for line in fout`: the next line with its "\n" (only that ends a line of a binary file; a
 * last line may have none). Returns 0 at the end.
 */
static int pipe_next(pipe_lines *p, const unsigned char **line, size_t *n)
{
    for (;;) {
        const unsigned char *nl = p->end > p->scanned ? memchr(p->buf + p->scanned, '\n', p->end - p->scanned) : NULL;
        if (nl) {
            *line = p->buf + p->start;
            *n = (size_t)(nl + 1 - *line);
            p->start = p->scanned = (size_t)(nl + 1 - p->buf);
            return 1;
        }
        p->scanned = p->end;
        if (p->eof) {
            if (p->end == p->start) return 0;
            *line = p->buf + p->start;
            *n = p->end - p->start;
            p->start = p->scanned = p->end;
            return 1;
        }
        if (p->start > 0) {
            memmove(p->buf, p->buf + p->start, p->end - p->start);
            p->end -= p->start;
            p->scanned -= p->start;
            p->start = 0;
        }
        if (p->end == p->cap) {
            p->cap *= 2;
            p->buf = xrealloc(p->buf, p->cap);
        }
        const ssize_t got = read(p->fd, p->buf + p->end, p->cap - p->end);
        if (got < 0) {
            if (errno == EINTR) continue;
            die("cannot read the output of a command: %s", strerror(errno));
        }
        if (got == 0) p->eof = 1;
        else p->end += (size_t)got;
    }
}

/* ------------------------------------------------------------------------- */
/* alignment()                                                                */
/* ------------------------------------------------------------------------- */

typedef struct {
    char *path;
    FILE *file;
    char *buffer;
} tmp_file;

/* The alignments that vg giraffe writes, each to the temporary file that the name of its read tells. */
static void distribute_alignments(int fd, const char *cmd, tmp_file *alignment_outs)
{
    static const size_t checked[8] = {2, 3, 6, 7, 8, 9, 10, 11};
    pipe_lines p = {fd, xmalloc(1 << 20), 1 << 20, 0, 0, 0, 0};
    fields l = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    unsigned long long lineno = 0;
    while (pipe_next(&p, &line, &n)) {
        lineno++;
        /* line = line.decode("utf-8") */
        if (!utf8_valid(line, n))
            die("line %llu of the output of this command is not UTF-8 text (Python: UnicodeDecodeError): %s", lineno, cmd);
        const span text = span_strip(line, n);
        split_tabs(&l, text.s, text.n);

        int asterisk = 0;
        for (int k = 0; k < 8; k++) {
            if (checked[k] >= l.n)
                die("line %llu of the output of this command has fewer than 12 fields (Python: IndexError): %s", lineno, cmd);
            if (span_is(l.f[checked[k]], "*")) {
                asterisk = 1;
                break;
            }
        }
        if (asterisk) continue;

        /* ind = int(l[0].rsplit("_", 3)[2]) */
        span part[4];
        if (rsplit_name(l.f[0], part) < 3)
            die("line %llu of the output of this command: the name of the read has fewer than two _ (Python: "
                "IndexError): %s",
                lineno, cmd);
        const span number = part[2];
        if (!all_ascii(number.s, number.n))
            unsupported("line %llu of the output of a command: the number in the name of the read is written with "
                        "characters outside ASCII: %s",
                        lineno, cmd);
        int64_t ind;
        const int rc = py_parse_int((const char *)number.s, number.n, &ind);
        if (rc == PY_INT_INVALID)
            die("line %llu of the output of this command: the name of the read has no number before its last _ "
                "(Python: ValueError): %s",
                lineno, cmd);
        if (rc == PY_INT_HUGE || ind < 0 || ind >= TMP_ALIGNMENT_FILE_COUNT)
            die("line %llu of the output of this command: the number in the name of the read is not one of 0 to %d "
                "(Python: KeyError): %s",
                lineno, TMP_ALIGNMENT_FILE_COUNT - 1, cmd);

        /* alignment_out_fh.write(line): the line as it came */
        fwrite(line, 1, n, alignment_outs[ind].file);
    }
    fields_free(&l);
    free(p.buf);
}

static void alignment(const char *work_dir, const char *index_prefix, long long thread, int directional, int compress,
                      const char *vg_path, int single_end)
{
    char *index_prefix_ct = xasprintf("%s.wl.C2T", index_prefix);
    char *index_prefix_ga = xasprintf("%s.wl.G2A", index_prefix);

    /* read1_alignment_type, read2_alignment_type */
    const int read1_first = 0, read1_last = directional ? 0 : 1;
    const int read2_first = directional ? 1 : 0, read2_last = 1;

    tmp_file *alignment_outs = xmalloc(TMP_ALIGNMENT_FILE_COUNT * sizeof *alignment_outs);
    for (int i = 0; i < TMP_ALIGNMENT_FILE_COUNT; i++) {
        tmp_file *t = &alignment_outs[i];
        t->path = xasprintf("%s/alignment.%d.gaf", work_dir, i);
        t->file = fopen(t->path, "w");
        if (!t->file) die("cannot create %s: %s", t->path, strerror(errno));
        t->buffer = xmalloc(TMP_FILE_BUFFER);
        setvbuf(t->file, t->buffer, _IOFBF, TMP_FILE_BUFFER);
    }

    for (int ref = 0; ref < 2; ref++) {
        const char *ref_type = conversion_types[ref];
        for (int r1 = read1_first; r1 <= read1_last; r1++) {
            for (int r2 = read2_first; r2 <= read2_last; r2++) {
                const char *read_type1 = conversion_types[r1], *read_type2 = conversion_types[r2];
                if (r1 == r2) continue;
                out_printf("Aligning R1(%s) & R2(%s) on reference(%s)\n", read_type1, read_type2, ref_type);

                const char *gz = compress ? ".gz" : "";
                char *fq1 = xasprintf("%s/%s.R1.fastq%s", work_dir, read_type1, gz);
                char *fq2 = xasprintf("%s/%s.R2.fastq%s", work_dir, read_type2, gz);
                const char *prefix = ref == 1 ? index_prefix_ga : index_prefix_ct;

                strbuf giraffe_input = {NULL, 0, 0};
                sb_printf(&giraffe_input, "-f %s", fq1);
                if (!single_end && path_exists(fq2)) sb_printf(&giraffe_input, " -f %s", fq2);

                char *alignment_log = xasprintf("%s/alignment.Ref_%s.R1_%s.R2_%s.log", work_dir, ref_type, read_type1, read_type2);

                char *dist_fp = xasprintf("%s.dist", prefix);
                char *gbz_fp = xasprintf("%s.giraffe.gbz", prefix);
                char *min1_fp = xasprintf("%s.min", prefix);                     /* vg version <= 1.62 */
                char *min2_fp = xasprintf("%s.shortread.withzip.min", prefix);   /* vg version >= 1.63 */
                char *zipcode_fp = xasprintf("%s.shortread.zipcodes", prefix);

                if (!path_exists(dist_fp)) die("%s is not there (Python: AssertionError)", dist_fp);
                if (!path_exists(gbz_fp)) die("%s is not there (Python: AssertionError)", gbz_fp);
                if (!(path_exists(min1_fp) || path_exists(min2_fp)))
                    die("neither %s nor %s is there (Python: AssertionError)", min1_fp, min2_fp);
                if (path_exists(min2_fp) && !path_exists(zipcode_fp)) die("%s is not there (Python: AssertionError)", zipcode_fp);

                strbuf index_params = {NULL, 0, 0};
                sb_printf(&index_params, "-Z %s -d %s", gbz_fp, dist_fp);
                if (path_exists(min1_fp)) sb_printf(&index_params, " -m %s", min1_fp);
                else sb_printf(&index_params, " -m %s -z %s", min2_fp, zipcode_fp);

                char *cmd = xasprintf("%s giraffe -p -t %lld -o gaf -M 2 --named-coordinates %s %s", vg_path, thread,
                                      sb_cstr(&index_params), sb_cstr(&giraffe_input));

                FILE *alignment_log_fh = out_open(alignment_log);
                fputs("Command used: \n", alignment_log_fh);
                if (!utf8_valid((const unsigned char *)cmd, strlen(cmd))) {
                    /* alignment_log_fh.write(cmd + "\n\n") fails; the log is closed with its first line */
                    out_close(alignment_log_fh, alignment_log);
                    die("the command for vg has a file name that is not UTF-8 text and cannot be written into the log "
                        "(Python: UnicodeEncodeError): %s", cmd);
                }
                fprintf(alignment_log_fh, "%s\n\n", cmd);
                out_close(alignment_log_fh, alignment_log);

                /* what the command writes to its standard error follows in the log */
                shell_command se = command_start(cmd, alignment_log);
                distribute_alignments(se.out, cmd, alignment_outs);
                command_wait(&se, cmd);

                free(cmd);
                sb_free(&index_params);
                free(zipcode_fp);
                free(min2_fp);
                free(min1_fp);
                free(gbz_fp);
                free(dist_fp);
                free(alignment_log);
                sb_free(&giraffe_input);
                free(fq2);
                free(fq1);
            }
        }
    }

    for (int i = 0; i < TMP_ALIGNMENT_FILE_COUNT; i++) {
        tmp_file *t = &alignment_outs[i];
        out_close(t->file, t->path);
        free(t->buffer);
        free(t->path);
    }
    free(alignment_outs);
    free(index_prefix_ga);
    free(index_prefix_ct);
}

/* ------------------------------------------------------------------------- */
/* tmp_gaf_processing()                                                       */
/* ------------------------------------------------------------------------- */

/* Memory that is kept for as long as one temporary file is worked on. */
typedef struct arena_block {
    struct arena_block *next;
    size_t used, cap;
} arena_block;

typedef struct {
    arena_block *blocks;
} arena;

static void *arena_get(arena *a, size_t n)
{
    n = (n + 7) & ~(size_t)7;
    arena_block *b = a->blocks;
    if (!b || b->cap - b->used < n) {
        size_t cap = (size_t)1 << 22;
        if (cap < n) cap = n;
        b = xmalloc(sizeof *b + cap);
        b->next = a->blocks;
        b->used = 0;
        b->cap = cap;
        a->blocks = b;
    }
    void *p = (unsigned char *)(b + 1) + b->used;
    b->used += n;
    return p;
}

static void arena_free(arena *a)
{
    while (a->blocks) {
        arena_block *next = a->blocks->next;
        free(a->blocks);
        a->blocks = next;
    }
}

#define NO_RECORD UINT32_MAX

/* one alignment: newl, the fields of its line as they are written again */
typedef struct {
    span *f;
    uint32_t n;
    uint32_t next; /* the next alignment of the same end of the same read, or NO_RECORD */
} gaf_record;

/* reads[query_name]: the alignments of read 1 and those of read 2, each in the order of the file */
typedef struct {
    uint32_t head[2], tail[2];
} read_ends;

typedef struct {
    uint32_t *v;
    size_t n, cap;
} id_list;

static void id_push(id_list *l, uint32_t v)
{
    if (l->n == l->cap) {
        l->cap = l->cap ? l->cap * 2 : 16;
        l->v = xrealloc(l->v, l->cap * sizeof *l->v);
    }
    l->v[l->n++] = v;
}

/*
 * Why a temporary file could not be worked on. The Python program raises an exception in one
 * of its worker processes there; the main thread of this program reports it.
 */
typedef struct {
    char *text;
    int declined; /* it is input that this program does not follow, rather than an error */
} merge_problem;

static int merge_fail(merge_problem *p, int declined, const char *fmt, ...) __attribute__((format(printf, 3, 4)));
static int merge_fail(merge_problem *p, int declined, const char *fmt, ...)
{
    char text[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(text, sizeof text, fmt, ap);
    va_end(ap);
    p->text = xstrdup(text);
    p->declined = declined;
    return -1;
}

/* a piece of text for a message */
#define SHOWN(text) (int)((text).n > 200 ? 200 : (text).n), (const char *)(text).s

/* int(text): 0 and *value, or -1 with the problem told */
static int merge_int(span text, const char *what, const char *path, span read, merge_problem *p, int64_t *value)
{
    if (!all_ascii(text.s, text.n))
        return merge_fail(p, 1, "%s: read %.*s: %s is written with characters outside ASCII: %.*s", path, SHOWN(read), what,
                          SHOWN(text));
    const int rc = py_parse_int((const char *)text.s, text.n, value);
    if (rc == PY_INT_HUGE)
        return merge_fail(p, 1, "%s: read %.*s: %s is a number of more than 18 digits: %.*s", path, SHOWN(read), what,
                          SHOWN(text));
    if (rc != PY_INT_OK)
        return merge_fail(p, 0, "%s: read %.*s: %s is not a whole number (Python: ValueError): %.*s", path, SHOWN(read),
                          what, SHOWN(text));
    return 0;
}

/* "\t".join(read_alignment) + more + "\n" */
static void add_alignment(strbuf *out, const gaf_record *r, const char *more)
{
    for (uint32_t j = 0; j < r->n; j++) {
        if (j) sb_addc(out, '\t');
        sb_add(out, r->f[j].s, r->f[j].n);
    }
    if (more) sb_adds(out, more);
    sb_addc(out, '\n');
}

/* Whether two alignments are one and the same line. No field holds a tab, so the fields tell. */
static int same_alignment(const gaf_record *a, const gaf_record *b)
{
    if (a->n != b->n) return 0;
    for (uint32_t j = 0; j < a->n; j++)
        if (!span_eq(a->f[j], b->f[j])) return 0;
    return 1;
}

/* e.split(":")[-1] */
static span after_last_colon(span e)
{
    size_t i = e.n;
    while (i > 0 && e.s[i - 1] != ':') i--;
    const span r = {e.s + i, e.n - i};
    return r;
}

/* ---- the segments that paths have in common ---- */

typedef struct {
    span key;
    uint32_t round; /* the read that the entry was made for */
    uint32_t last;  /* the last of the paths, counted from 0, that all had the segment */
} segment_slot;

typedef struct {
    span *piece; /* the segments of the path that was parsed last: piece[first .. first + npieces) */
    size_t first, npieces, piece_cap;
    segment_slot *slot; /* a set of segments */
    size_t nslots;
    uint32_t round;
    id_list all, best, by_as;
} merge_scratch;

static void piece_push(merge_scratch *s, const unsigned char *begin, const unsigned char *end)
{
    if (s->npieces == s->piece_cap) {
        s->piece_cap = s->piece_cap ? s->piece_cap * 2 : 64;
        s->piece = xrealloc(s->piece, s->piece_cap * sizeof *s->piece);
    }
    s->piece[s->npieces].s = begin;
    s->piece[s->npieces].n = (size_t)(end - begin);
    s->npieces++;
}

/*
 * mcall.alignment_path_parse(path)[0]: the segments of a path such as ">12>13<15", step by
 * step as the Python function finds them. Returns -1 where that function raises AssertionError
 * (a path that does not begin with > or <, or has one of them with no segment after it, ...).
 */
static int path_segments(span path, merge_scratch *s)
{
    /* segment_ids = path.replace("<", ">").split(">") */
    s->first = s->npieces = 0;
    size_t markers = 0;
    const unsigned char *begin = path.s, *const end = path.s + path.n;
    for (const unsigned char *c = path.s; c < end; c++) {
        if (*c != '<' && *c != '>') continue;
        piece_push(s, begin, c);
        begin = c + 1;
        markers++;
    }
    piece_push(s, begin, end);

    if (s->piece[0].n == 0 && s->npieces > 1) {
        s->first = 1; /* del segment_ids[0] */
        s->npieces--;
        if (s->npieces == 1) return s->piece[1].n ? 0 : -1;
    }
    span *piece = s->piece + s->first;
    int has_empty = 0;
    for (size_t i = 0; i < s->npieces; i++)
        if (piece[i].n == 0) has_empty = 1;
    if (has_empty) {
        /* segment_ids[:-1] = filter(None, segment_ids[:-1]) */
        size_t kept = 0;
        for (size_t i = 0; i + 1 < s->npieces; i++)
            if (piece[i].n) piece[kept++] = piece[i];
        piece[kept++] = piece[s->npieces - 1];
        s->npieces = kept;
    }
    if (s->npieces != markers) return -1;          /* assert len(segment_ids) == len(orientations) */
    if (piece[s->npieces - 1].n == 0) return -1;   /* assert segment_ids[-1] != "" */
    return 0;
}

static inline uint64_t segment_hash(span key)
{
    uint64_t h = 0xCBF29CE484222325ull;
    for (size_t i = 0; i < key.n; i++) h = (h ^ key.s[i]) * 0x100000001B3ull;
    return h ^ (h >> 32);
}

/* the slot of the segment in the set of this read, or the free slot where it belongs */
static segment_slot *segment_find(merge_scratch *s, span key)
{
    size_t p = (size_t)(segment_hash(key) & (s->nslots - 1));
    for (;;) {
        segment_slot *slot = &s->slot[p];
        if (slot->round != s->round || span_eq(slot->key, key)) return slot;
        p = (p + 1) & (s->nslots - 1);
    }
}

/*
 * shared_segments: the segments of the first path, intersected with the segments of every path.
 * Returns whether one is left, or -1 where a path is not one that alignment_path_parse() takes.
 */
static int have_shared_segment(const gaf_record *rec, const id_list *alignments, merge_scratch *s)
{
    size_t shared = 0;
    for (size_t a = 0; a < alignments->n; a++) {
        if (path_segments(rec[alignments->v[a]].f[5], s) != 0) return -1;
        const span *piece = s->piece + s->first;
        if (a == 0) {
            size_t want = 16;
            while (want < 2 * s->npieces) want *= 2;
            if (want > s->nslots || s->round == UINT32_MAX) {
                if (want < s->nslots) want = s->nslots;
                free(s->slot);
                s->slot = xmalloc(want * sizeof *s->slot);
                memset(s->slot, 0, want * sizeof *s->slot);
                s->nslots = want;
                s->round = 0;
            }
            s->round++; /* the entries of earlier reads are free slots from here on */
            for (size_t i = 0; i < s->npieces; i++) {
                segment_slot *slot = segment_find(s, piece[i]);
                if (slot->round == s->round) continue;
                slot->key = piece[i];
                slot->round = s->round;
                slot->last = 0;
                shared++;
            }
            continue;
        }
        if (shared == 0) continue; /* nothing is left; the other paths are still looked at as paths */
        size_t still = 0;
        for (size_t i = 0; i < s->npieces; i++) {
            segment_slot *slot = segment_find(s, piece[i]);
            if (slot->round != s->round || slot->last != (uint32_t)(a - 1)) continue;
            slot->last = (uint32_t)a;
            still++;
        }
        shared = still;
    }
    return shared > 0;
}

/*
 * tmp_gaf_processing(tmp_gaf_fp): the lines for alignment.gaf that one temporary file gives,
 * added to `result_gaf_str`. Returns 0, or -1 with the problem told.
 *
 * Every line gets the name that the read had before its conversion and three tags at its end:
 * ri:i: (1 for the read that has a next one in its fragment, else 2), os:Z: (the sequence
 * before the conversion) and rc:Z: (CT or GA, the conversion). The tag of vg giraffe that
 * names the other read of the fragment (fn:Z: or fp:Z:) is left out.
 *
 * Of several alignments of one end of a read, one is written: the one with the highest mapping
 * quality; among equals the one with the highest alignment score; among equals the first. If
 * those equals have no segment in common, the line gets the tag mp:i:1 (multi-mapped).
 */
static int tmp_gaf_processing(const char *tmp_gaf_fp, strbuf *result_gaf_str, merge_problem *problem)
{
    line_reader *f = lr_open(tmp_gaf_fp, 0);
    if (!f) return merge_fail(problem, 0, "cannot open %s: %s", tmp_gaf_fp, strerror(errno));

    arena mem = {NULL};
    strtab reads;
    strtab_init(&reads);
    read_ends *ends = NULL;
    size_t ends_cap = 0;
    gaf_record *rec = NULL;
    size_t nrec = 0, rec_cap = 0;
    fields l = {NULL, 0, 0};
    merge_scratch scratch;
    memset(&scratch, 0, sizeof scratch);
    int status = -1;

    const unsigned char *line;
    size_t n;
    int terminated, rc;
    unsigned long long lineno = 0;
    while ((rc = lr_next(f, &line, &n, &terminated)) > 0) {
        lineno++;
        /* l = l.strip().split("\t") */
        const span stripped = span_strip(line, n);
        unsigned char *text = arena_get(&mem, stripped.n ? stripped.n : 1);
        if (stripped.n) memcpy(text, stripped.s, stripped.n);
        split_tabs(&l, text, stripped.n);

        /* query_name, read_conversion, original_seq from l[0].rsplit("_", 3) */
        span part[4];
        if (rsplit_name(l.f[0], part) < 4 || utf8_count(part[1].s, part[1].n) < 3) {
            merge_fail(problem, 0,
                       "%s: line %llu: the name of the read is not <name>_<C2T or G2A>_<number>_<sequence> (Python: "
                       "IndexError)",
                       tmp_gaf_fp, lineno);
            goto done;
        }
        const span query_name = part[0], original_seq = part[3];
        const size_t c0 = utf8_first(part[1].s, part[1].n);
        const size_t c1 = utf8_first(part[1].s + c0, part[1].n - c0);
        const size_t c2 = utf8_first(part[1].s + c0 + c1, part[1].n - c0 - c1);

        l.f[0] = query_name; /* newl[0] = query_name */
        size_t pop_i = SIZE_MAX;
        int r1 = 0, r2 = 0;
        for (size_t j = 0; j < l.n; j++) {
            if (span_starts(l.f[j], "fn:Z:")) {
                r1 = 1;
                pop_i = j;
            }
            if (span_starts(l.f[j], "fp:Z:")) {
                r2 = 1;
                pop_i = j;
            }
        }
        if (r1 && r2) {
            merge_fail(problem, 0, "%s: line %llu: an alignment with both a fn:Z: and a fp:Z: tag (Python: AssertionError)",
                       tmp_gaf_fp, lineno);
            goto done;
        }
        if (l.n > UINT32_MAX - 3 || nrec == NO_RECORD) {
            merge_fail(problem, 1, "%s: line %llu: more fields or more alignments than this program takes", tmp_gaf_fp, lineno);
            goto done;
        }

        span *newl = arena_get(&mem, (l.n + 3) * sizeof *newl);
        uint32_t m = 0;
        for (size_t j = 0; j < l.n; j++)
            if (j != pop_i) newl[m++] = l.f[j];
        /* ri:i:{ri} */
        newl[m].s = (const unsigned char *)(r1 ? "ri:i:1" : "ri:i:2");
        newl[m++].n = 6;
        /* os:Z:{original_seq} */
        unsigned char *tag = arena_get(&mem, 5 + original_seq.n);
        memcpy(tag, "os:Z:", 5);
        if (original_seq.n) memcpy(tag + 5, original_seq.s, original_seq.n);
        newl[m].s = tag;
        newl[m++].n = 5 + original_seq.n;
        /* rc:Z:{read_conversion}: the first and the third character of the conversion */
        tag = arena_get(&mem, 5 + c0 + c2);
        memcpy(tag, "rc:Z:", 5);
        memcpy(tag + 5, part[1].s, c0);
        memcpy(tag + 5 + c0, part[1].s + c0 + c1, c2);
        newl[m].s = tag;
        newl[m++].n = 5 + c0 + c2;

        /* reads[query_name][ri - 1].append(newl) */
        if (nrec == rec_cap) {
            rec_cap = rec_cap ? rec_cap * 2 : 4096;
            rec = xrealloc(rec, rec_cap * sizeof *rec);
        }
        rec[nrec].f = newl;
        rec[nrec].n = m;
        rec[nrec].next = NO_RECORD;
        int added;
        const uint32_t id = strtab_intern(&reads, query_name.s, query_name.n, &added);
        if (id >= ends_cap) {
            ends_cap = ends_cap ? ends_cap * 2 : 4096;
            ends = xrealloc(ends, ends_cap * sizeof *ends);
        }
        if (added) ends[id].head[0] = ends[id].head[1] = ends[id].tail[0] = ends[id].tail[1] = NO_RECORD;
        const int e = r1 ? 0 : 1;
        if (ends[id].head[e] == NO_RECORD) ends[id].head[e] = (uint32_t)nrec;
        else rec[ends[id].tail[e]].next = (uint32_t)nrec;
        ends[id].tail[e] = (uint32_t)nrec;
        nrec++;
    }
    if (rc < 0) {
        merge_fail(problem, lr_unsupported(f), "%s", lr_error(f));
        goto done;
    }

    id_list *all = &scratch.all, *best = &scratch.best, *by_as = &scratch.by_as;
    for (uint32_t id = 0; id < reads.count; id++) {
        const span read = strtab_key(&reads, id);
        for (int e = 0; e < 2; e++) {
            const uint32_t head = ends[id].head[e];
            if (head == NO_RECORD) continue;
            if (head == ends[id].tail[e]) {
                add_alignment(result_gaf_str, &rec[head], NULL);
                continue;
            }
            all->n = best->n = by_as->n = 0;
            for (uint32_t k = head; k != NO_RECORD; k = rec[k].next) id_push(all, k);

            /* best_alignments: the alignments with the highest mapping quality */
            int64_t best_score = -1, score;
            for (size_t i = 0; i < all->n; i++) {
                const gaf_record *a = &rec[all->v[i]];
                if (a->n < 12) {
                    merge_fail(problem, 0, "%s: read %.*s: an alignment with fewer than 12 fields (Python: IndexError)",
                               tmp_gaf_fp, SHOWN(read));
                    goto done;
                }
                if (merge_int(a->f[11], "a mapping quality", tmp_gaf_fp, read, problem, &score) != 0) goto done;
                if (score > best_score) best_score = score;
            }
            for (size_t i = 0; i < all->n; i++) {
                if (merge_int(rec[all->v[i]].f[11], "a mapping quality", tmp_gaf_fp, read, problem, &score) != 0) goto done;
                if (score == best_score) id_push(best, all->v[i]);
            }
            if (best->n == 1) {
                add_alignment(result_gaf_str, &rec[best->v[0]], NULL);
                continue;
            }

            /* gaf_line_set: are they all one and the same line? */
            int one_line = best->n > 0;
            for (size_t i = 1; i < best->n && one_line; i++) one_line = same_alignment(&rec[best->v[0]], &rec[best->v[i]]);
            if (one_line) {
                add_alignment(result_gaf_str, &rec[best->v[0]], NULL);
                continue;
            }

            /* best_alignments_by_as: of these, the alignments with the highest alignment score */
            best_score = -1;
            for (size_t i = 0; i < best->n; i++) {
                const gaf_record *a = &rec[best->v[i]];
                for (uint32_t j = 0; j < a->n; j++) {
                    if (!span_starts(a->f[j], "AS:i:")) continue;
                    if (merge_int(after_last_colon(a->f[j]), "an alignment score", tmp_gaf_fp, read, problem, &score) != 0)
                        goto done;
                    if (score > best_score) best_score = score;
                }
            }
            for (size_t i = 0; i < best->n; i++) {
                const gaf_record *a = &rec[best->v[i]];
                for (uint32_t j = 0; j < a->n; j++) {
                    if (!span_starts(a->f[j], "AS:i:")) continue;
                    if (merge_int(after_last_colon(a->f[j]), "an alignment score", tmp_gaf_fp, read, problem, &score) != 0)
                        goto done;
                    if (score == best_score) id_push(by_as, best->v[i]);
                }
            }
            if (by_as->n == 1) {
                add_alignment(result_gaf_str, &rec[by_as->v[0]], NULL);
                continue;
            }

            /* shared_segments: do the paths of these alignments have a segment in common? */
            const int shared = have_shared_segment(rec, by_as, &scratch);
            if (shared < 0) {
                merge_fail(problem, 0,
                           "%s: read %.*s: the path of an alignment is not a row of segments with > or < before each "
                           "(Python: AssertionError)",
                           tmp_gaf_fp, SHOWN(read));
                goto done;
            }
            if (by_as->n == 0) {
                /* best_alignments_by_as[0] */
                merge_fail(problem, 0,
                           "%s: read %.*s: none of several alignments has a mapping quality and an alignment score "
                           "(AS:i:) of -1 or more (Python: IndexError)",
                           tmp_gaf_fp, SHOWN(read));
                goto done;
            }
            add_alignment(result_gaf_str, &rec[by_as->v[0]], shared ? NULL : "\tmp:i:1");
        }
    }
    status = 0;

done:
    free(scratch.piece);
    free(scratch.slot);
    free(scratch.all.v);
    free(scratch.best.v);
    free(scratch.by_as.v);
    fields_free(&l);
    free(rec);
    free(ends);
    strtab_free(&reads);
    arena_free(&mem);
    lr_close(f);
    return status;
}

/* ------------------------------------------------------------------------- */
/* alignment_merge_main()                                                     */
/* ------------------------------------------------------------------------- */

typedef struct {
    strbuf text; /* result_gaf_str */
    merge_problem problem;
    int done;
} merge_result;

typedef struct {
    const char *working_dir;
    merge_result result[TMP_ALIGNMENT_FILE_COUNT];
    int next_job;   /* the next temporary file to work on */
    int next_write; /* the next result to write */
    int window;     /* how far the workers may get ahead of the writing */
    int stop;
    pthread_mutex_t lock;
    pthread_cond_t changed;
} merge_state;

static void merge_one(merge_state *m, int i)
{
    char name[64];
    snprintf(name, sizeof name, "alignment.%d.gaf", i);
    char *input_gaf_fp = path_join(m->working_dir, name);
    tmp_gaf_processing(input_gaf_fp, &m->result[i].text, &m->result[i].problem);
    free(input_gaf_fp);
}

static void *merge_worker(void *arg)
{
    merge_state *m = arg;
    for (;;) {
        pthread_mutex_lock(&m->lock);
        while (!m->stop && m->next_job < TMP_ALIGNMENT_FILE_COUNT && m->next_job >= m->next_write + m->window)
            pthread_cond_wait(&m->changed, &m->lock);
        if (m->stop || m->next_job >= TMP_ALIGNMENT_FILE_COUNT) {
            pthread_mutex_unlock(&m->lock);
            return NULL;
        }
        const int i = m->next_job++;
        pthread_mutex_unlock(&m->lock);

        merge_one(m, i);

        pthread_mutex_lock(&m->lock);
        m->result[i].done = 1;
        pthread_cond_broadcast(&m->changed);
        pthread_mutex_unlock(&m->lock);
    }
}

static void alignment_merge_main(const char *working_dir, long long worker_num)
{
    /* the first worker process is started: what was printed during the alignment is written now */
    out_flush_before_workers();

    char *output_gaf_fp = path_join(working_dir, "alignment.gaf");
    /* the writer of the Python program has the file before anything is put together */
    FILE *fh = out_open(output_gaf_fp);

    if (worker_num < 1)
        die("-t %lld: the alignments are put together by that many workers; with none, the Python program waits "
            "forever at this point",
            worker_num);

    merge_state *m = xmalloc(sizeof *m);
    memset(m, 0, sizeof *m);
    m->working_dir = working_dir;
    pthread_mutex_init(&m->lock, NULL);
    pthread_cond_init(&m->changed, NULL);

    /* One worker is the main thread itself. More of them are threads, and the main thread writes. */
    const int workers = worker_num > TMP_ALIGNMENT_FILE_COUNT ? TMP_ALIGNMENT_FILE_COUNT : (int)worker_num;
    pthread_t *thread = xmalloc((size_t)workers * sizeof *thread);
    int started = 0;
    m->window = 2 * workers;
    if (workers > 1)
        while (started < workers && pthread_create(&thread[started], NULL, merge_worker, m) == 0) started++;

    for (int i = 0; i < TMP_ALIGNMENT_FILE_COUNT; i++) {
        merge_result *r = &m->result[i];
        if (started == 0) {
            merge_one(m, i);
        } else {
            pthread_mutex_lock(&m->lock);
            while (!r->done) pthread_cond_wait(&m->changed, &m->lock);
            pthread_mutex_unlock(&m->lock);
        }
        if (r->problem.text) {
            /* what the files before this one gave is written; the other workers end their file and stop */
            pthread_mutex_lock(&m->lock);
            m->stop = 1;
            pthread_cond_broadcast(&m->changed);
            pthread_mutex_unlock(&m->lock);
            for (int t = 0; t < started; t++) pthread_join(thread[t], NULL);
            if (r->problem.declined) unsupported("%s", r->problem.text);
            die("%s -- the worker of the Python program ends here, and the program then waits forever", r->problem.text);
        }
        if (r->text.n) fwrite(r->text.s, 1, r->text.n, fh);
        sb_free(&r->text);
        if (started) {
            pthread_mutex_lock(&m->lock);
            m->next_write = i + 1;
            pthread_cond_broadcast(&m->changed);
            pthread_mutex_unlock(&m->lock);
        }
    }
    for (int t = 0; t < started; t++) pthread_join(thread[t], NULL);
    out_close(fh, output_gaf_fp);

    pthread_cond_destroy(&m->changed);
    pthread_mutex_destroy(&m->lock);
    free(thread);
    free(m);
    free(output_gaf_fp);
}

/* ------------------------------------------------------------------------- */
/* alignment_clenup() and the commands                                        */
/* ------------------------------------------------------------------------- */

/* if os.path.exists(fn): os.remove(fn) */
static void remove_if_there(char *fn)
{
    if (path_exists(fn) && unlink(fn) != 0) die("cannot remove %s: %s", fn, strerror(errno));
    free(fn);
}

static void alignment_clenup(const char *work_dir)
{
    static const char *const read_names[2] = {"R1", "R2"};
    static const char *const formats[2] = {"fastq", "fastq.gz"};
    /* Converted FASTQ files removal */
    for (int ct = 0; ct < 2; ct++)
        for (int ri = 0; ri < 2; ri++)
            for (int fmt = 0; fmt < 2; fmt++)
                remove_if_there(xasprintf("%s/%s.%s.%s", work_dir, conversion_types[ct], read_names[ri], formats[fmt]));
    /* TMP alignment files removal */
    for (int i = 0; i < TMP_ALIGNMENT_FILE_COUNT; i++) remove_if_there(xasprintf("%s/alignment.%d.gaf", work_dir, i));
}

void alignment_main(const char *fq1, const char *fq2, const char *work_dir, const char *index_prefix, int compress,
                    long long thread, int directional, const char *vg_path)
{
    fastq_converter(fq1, fq2, work_dir, compress, directional, TMP_ALIGNMENT_FILE_COUNT);
    alignment(work_dir, index_prefix, thread, directional, compress, vg_path, fq2 == NULL);
    alignment_merge_main(work_dir, thread);
    /* time.sleep(5) of the Python program gives its worker processes time to be gone; there are none here */
    alignment_clenup(work_dir);
}

void alignment_merge_command(const char *work_dir, long long thread)
{
    alignment_merge_main(work_dir, thread);
    alignment_clenup(work_dir);
}
