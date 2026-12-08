/*
 * cpgtable.c -- utility.get_all_cpg_from_graph() with utility.GFASimple.
 */
#define _GNU_SOURCE
#include "cpgtable.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "pyio.h"
#include "pytext.h"
#include "util.h"

enum {
    SEG_DEFINED = 1,     /* a key of _segment */
    SEG_HG38 = 2,        /* in _hg38_segments */
    SEG_HAS_OFFSET = 4,  /* a key of _segment_offset */
    SEG_CHROM_NONE = 8,  /* the chrom stored there is None */
    SEG_OFFSET_NONE = 16 /* the offset stored there is None */
};

/* _link_forward[segID1][segID2] = (dir1, dir2) */
typedef struct {
    uint32_t src, dst;
    uint32_t next;  /* the next key of _link_forward[segID1], or STRTAB_NONE */
    uint32_t minus; /* 1: dir1 == "-"; 2: dir2 == "-" */
} simple_link;

typedef struct {
    strtab names; /* every name of an S or an L line */
    /* for every name */
    uint8_t *flags;
    uint64_t *seq_start, *seq_len; /* _segment[name], in capitals */
    uint32_t *chrom;               /* _segment_offset[name]: number of the text in `chroms` */
    int64_t *offset;
    uint32_t *link_first, *link_last; /* the keys of _link_forward[name], in the order of the dict */
    size_t name_cap;

    uint32_t *seg_order; /* the keys of _segment in the order of the dict */
    size_t nseg, seg_cap;
    uint32_t *src_order; /* the keys of _link_forward in the order of the dict */
    size_t nsrc, src_cap;

    char *seqs;
    size_t seqs_len, seqs_cap;
    strtab chroms;

    simple_link *links;
    size_t nlink, link_cap;
    uint32_t *pair_slot; /* hash table over (src, dst): number of the link + 1, or 0 */
    size_t pair_nslots;
} gfa_simple;

static void push_u32(uint32_t **list, size_t *count, size_t *cap, uint32_t value)
{
    if (*count == *cap) {
        *cap = *cap ? *cap * 2 : 1024;
        *list = xrealloc(*list, *cap * sizeof(uint32_t));
    }
    (*list)[(*count)++] = value;
}

/* The number of a name; a new one starts as "not a segment, no links". */
static uint32_t name_id(gfa_simple *g, span name)
{
    int added;
    const uint32_t id = strtab_intern(&g->names, name.s, name.n, &added);
    if (!added) return id;
    if (g->names.count > g->name_cap) {
        size_t cap = g->name_cap ? g->name_cap * 2 : 1024;
        g->flags = xrealloc(g->flags, cap);
        g->seq_start = xrealloc(g->seq_start, cap * sizeof(uint64_t));
        g->seq_len = xrealloc(g->seq_len, cap * sizeof(uint64_t));
        g->chrom = xrealloc(g->chrom, cap * sizeof(uint32_t));
        g->offset = xrealloc(g->offset, cap * sizeof(int64_t));
        g->link_first = xrealloc(g->link_first, cap * sizeof(uint32_t));
        g->link_last = xrealloc(g->link_last, cap * sizeof(uint32_t));
        g->name_cap = cap;
    }
    g->flags[id] = 0;
    g->seq_start[id] = g->seq_len[id] = 0;
    g->chrom[id] = 0;
    g->offset[id] = 0;
    g->link_first[id] = g->link_last[id] = STRTAB_NONE;
    return id;
}

static inline size_t pair_hash(uint32_t src, uint32_t dst)
{
    uint64_t h = ((uint64_t)src << 32) | dst;
    h ^= h >> 33;
    h *= 0xFF51AFD7ED558CCDull;
    h ^= h >> 33;
    h *= 0xC4CEB9FE1A85EC53ull;
    h ^= h >> 33;
    return (size_t)h;
}

/* self._link_forward[segID1][segID2] = (dir1, dir2) */
static void link_set(gfa_simple *g, uint32_t src, uint32_t dst, uint32_t minus)
{
    size_t p = pair_hash(src, dst) & (g->pair_nslots - 1);
    for (;;) {
        const uint32_t v = g->pair_slot[p];
        if (!v) break;
        simple_link *l = &g->links[v - 1];
        if (l->src == src && l->dst == dst) { /* the key is there: its place stays, its value changes */
            l->minus = minus;
            return;
        }
        p = (p + 1) & (g->pair_nslots - 1);
    }
    if (g->nlink >= UINT32_MAX - 2) unsupported("more than %u links in the graph", UINT32_MAX - 2);
    if (g->nlink == g->link_cap) {
        g->link_cap = g->link_cap ? g->link_cap * 2 : 1024;
        g->links = xrealloc(g->links, g->link_cap * sizeof(simple_link));
    }
    const uint32_t at = (uint32_t)g->nlink++;
    simple_link *l = &g->links[at];
    l->src = src;
    l->dst = dst;
    l->next = STRTAB_NONE;
    l->minus = minus;
    g->pair_slot[p] = at + 1;
    if (g->link_first[src] == STRTAB_NONE) {
        g->link_first[src] = at;
        push_u32(&g->src_order, &g->nsrc, &g->src_cap, src);
    } else g->links[g->link_last[src]].next = at;
    g->link_last[src] = at;

    if (g->nlink * 2 > g->pair_nslots) {
        const size_t nslots = g->pair_nslots * 2;
        uint32_t *slot = xmalloc(nslots * sizeof(uint32_t));
        memset(slot, 0, nslots * sizeof(uint32_t));
        for (size_t i = 0; i < g->nlink; i++) {
            size_t q = pair_hash(g->links[i].src, g->links[i].dst) & (nslots - 1);
            while (slot[q]) q = (q + 1) & (nslots - 1);
            slot[q] = (uint32_t)i + 1;
        }
        free(g->pair_slot);
        g->pair_slot = slot;
        g->pair_nslots = nslots;
    }
}

/* GFASimple.parse(gfa_file) */
static void simple_parse(gfa_simple *g, const char *path)
{
    memset(g, 0, sizeof *g);
    strtab_init(&g->names);
    strtab_init(&g->chroms);
    g->pair_nslots = 1024;
    g->pair_slot = xmalloc(g->pair_nslots * sizeof(uint32_t));
    memset(g->pair_slot, 0, g->pair_nslots * sizeof(uint32_t));

    const size_t path_len = strlen(path);
    const int gz = path_len >= 3 && memcmp(path + path_len - 3, ".gz", 3) == 0; /* gfa_file.endswith(".gz") */
    line_reader *in = lr_must_open(path, gz);
    char *what = xasprintf("%s: the offset in an SO:i: tag", path);
    fields f = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(in, &line, &n, &terminated) == 1) {
        lineno++;
        if (!n || (line[0] != 'S' && line[0] != 'L')) continue; /* if l[0] not in "SL": continue */
        const span text = span_strip(line, n);
        split_tabs(&f, text.s, text.n);

        if (span_is(f.f[0], "S")) {
            /* rt, segID, seq, *tags = l */
            if (f.n < 3) die("%s: line %llu: a segment line with fewer than 3 fields (Python: ValueError)", path, lineno);
            int ishg38 = 0, chrom_none = 1, offset_none = 1;
            span chrom = {NULL, 0};
            int64_t offset = 0;
            for (size_t i = 3; i < f.n; i++) {
                const span t = f.f[i];
                if (span_starts(t, "SN:Z:GRCh38.")) {
                    ishg38 = 1;
                    chrom.s = t.s + 12; /* chrom = t[12:] */
                    chrom.n = t.n - 12;
                    chrom_none = 0;
                }
                if (span_starts(t, "SO:i:")) {
                    const span number = {t.s + 5, t.n - 5}; /* offset = int(t[5:]) */
                    if (!py_int_field(number, what, &offset))
                        die("%s: line %llu: the offset in the SO:i: tag is not a whole number (Python: ValueError)", path,
                            lineno);
                    offset_none = 0;
                }
            }
            const uint32_t id = name_id(g, f.f[1]);
            uint8_t flags = g->flags[id];
            if (f.n - 3 > 2) { /* if len(tags) > 2: self._segment_offset[segID] = (chrom, offset) */
                flags = (uint8_t)((flags & ~(SEG_CHROM_NONE | SEG_OFFSET_NONE)) | SEG_HAS_OFFSET |
                                  (chrom_none ? SEG_CHROM_NONE : 0) | (offset_none ? SEG_OFFSET_NONE : 0));
                if (!chrom_none) g->chrom[id] = strtab_intern(&g->chroms, chrom.s, chrom.n, NULL);
                g->offset[id] = offset;
            }
            if (ishg38) flags |= SEG_HG38;

            /* self._segment[segID] = seq.upper() */
            const span seq = f.f[2];
            if (g->seqs_len + seq.n > g->seqs_cap) {
                size_t cap = g->seqs_cap ? g->seqs_cap : (1u << 20);
                while (cap < g->seqs_len + seq.n) cap *= 2;
                g->seqs = xrealloc(g->seqs, cap);
                g->seqs_cap = cap;
            }
            char *to = g->seqs + g->seqs_len;
            unsigned char seen = 0;
            for (size_t i = 0; i < seq.n; i++) {
                const unsigned char c = seq.s[i];
                seen |= c;
                to[i] = (char)((c >= 'a' && c <= 'z') ? c - 'a' + 'A' : c);
            }
            if (seen & 0x80)
                unsupported("%s: line %llu: a segment sequence with characters outside ASCII", path, lineno);
            g->seq_start[id] = g->seqs_len;
            g->seq_len[id] = seq.n;
            g->seqs_len += seq.n;
            if (!(flags & SEG_DEFINED)) {
                flags |= SEG_DEFINED;
                push_u32(&g->seg_order, &g->nseg, &g->seg_cap, id);
            }
            g->flags[id] = flags;
        } else if (span_is(f.f[0], "L")) {
            /* rt, segID1, dir1, segID2, dir2, *tags = l */
            if (f.n < 5) die("%s: line %llu: a link line with fewer than 5 fields (Python: ValueError)", path, lineno);
            const uint32_t src = name_id(g, f.f[1]);
            const uint32_t dst = name_id(g, f.f[3]);
            link_set(g, src, dst, (span_is(f.f[2], "-") ? 1u : 0u) | (span_is(f.f[4], "-") ? 2u : 0u));
        }
    }
    lr_close(in);
    fields_free(&f);
    free(what);
}

static void simple_free(gfa_simple *g)
{
    strtab_free(&g->names);
    strtab_free(&g->chroms);
    free(g->flags);
    free(g->seq_start);
    free(g->seq_len);
    free(g->chrom);
    free(g->offset);
    free(g->link_first);
    free(g->link_last);
    free(g->seg_order);
    free(g->src_order);
    free(g->seqs);
    free(g->links);
    free(g->pair_slot);
}

static void put(FILE *out, const void *data, size_t n)
{
    if (n) fwrite(data, 1, n, out);
}

static void put_span(FILE *out, span text) { put(out, text.s, text.n); }

/* chrom, offset = _segment_offset[segID], and the offset as a number */
static void need_offset(const gfa_simple *g, uint32_t id, const char *path)
{
    const span name = strtab_key(&g->names, id);
    if (!(g->flags[id] & SEG_HAS_OFFSET))
        die("%s: segment %.*s is a GRCh38 segment without more than two tags, so it has no position on the "
            "reference (Python: KeyError)",
            path, (int)name.n, (const char *)name.s);
}

static void need_offset_number(const gfa_simple *g, uint32_t id, const char *path)
{
    const span name = strtab_key(&g->names, id);
    if (g->flags[id] & SEG_OFFSET_NONE)
        die("%s: segment %.*s is a GRCh38 segment without an SO:i: tag, so it has no position on the reference "
            "(Python: TypeError)",
            path, (int)name.n, (const char *)name.s);
}

/* f"({chrom}:{position})" */
static void put_hg38_position(FILE *out, const gfa_simple *g, uint32_t id, int64_t position)
{
    fputc('(', out);
    if (g->flags[id] & SEG_CHROM_NONE) fputs("None", out);
    else put_span(out, strtab_key(&g->chroms, g->chrom[id]));
    fprintf(out, ":%lld)", (long long)position);
}

static int same_chrom(const gfa_simple *g, uint32_t a, uint32_t b)
{
    const int none_a = (g->flags[a] & SEG_CHROM_NONE) != 0, none_b = (g->flags[b] & SEG_CHROM_NONE) != 0;
    if (none_a || none_b) return none_a && none_b;
    return g->chrom[a] == g->chrom[b];
}

static inline char complement(char base)
{
    switch (base) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    default: return 0; /* not in "ACGT" */
    }
}

void graph_cpg_table(const char *gfa_path, const char *out_path)
{
    gfa_simple graph, *g = &graph;
    simple_parse(g, gfa_path);

    FILE *out = out_open(out_path);

    /* the CGs inside a segment */
    unsigned long long within_seg_cpg_index = 0;
    for (size_t k = 0; k < g->nseg; k++) {
        const uint32_t id = g->seg_order[k];
        const char *seq = g->seqs + g->seq_start[id];
        const size_t len = g->seq_len[id];
        const span name = strtab_key(&g->names, id);
        const int isref = (g->flags[id] & SEG_HG38) != 0;
        int checked = 0;

        size_t from = 0;
        while (from + 1 < len) {
            const char *c = memchr(seq + from, 'C', len - 1 - from);
            if (!c) break;
            const size_t pos = (size_t)(c - seq);
            from = pos + 1;
            if (seq[pos + 1] != 'G') continue;

            if (isref && !checked) {
                need_offset(g, id, gfa_path);
                need_offset_number(g, id, gfa_path);
                checked = 1;
            }
            fprintf(out, "C%llu\t", within_seg_cpg_index);
            put_span(out, name);
            fprintf(out, "\t%zu\t", pos);
            put_span(out, name);
            fprintf(out, "\t%zu\t", pos + 1);
            if (isref) {
                fputs("hg38", out);
                put_hg38_position(out, g, id, g->offset[id] + (int64_t)pos);
            } else fputs("Other", out);
            fputc('\n', out);
            within_seg_cpg_index++;
        }
    }

    /* the CGs that a link puts together */
    unsigned long long edge_cpg_index = 0;
    for (size_t k = 0; k < g->nsrc; k++) {
        const uint32_t id1 = g->src_order[k];
        const span name1 = strtab_key(&g->names, id1);
        for (uint32_t at = g->link_first[id1]; at != STRTAB_NONE; at = g->links[at].next) {
            const simple_link *l = &g->links[at];
            const uint32_t id2 = l->dst;
            const span name2 = strtab_key(&g->names, id2);
            if (!(g->flags[id1] & SEG_DEFINED))
                die("%s: a link of segment %.*s, which no segment line defines (Python: KeyError)", gfa_path,
                    (int)name1.n, (const char *)name1.s);
            if (!(g->flags[id2] & SEG_DEFINED))
                die("%s: a link to segment %.*s, which no segment line defines (Python: KeyError)", gfa_path,
                    (int)name2.n, (const char *)name2.s);
            const char *seq1 = g->seqs + g->seq_start[id1], *seq2 = g->seqs + g->seq_start[id2];
            const size_t len1 = g->seq_len[id1], len2 = g->seq_len[id2];
            if (!len1)
                die("%s: a link of segment %.*s, which has an empty sequence (Python: IndexError)", gfa_path,
                    (int)name1.n, (const char *)name1.s);
            if (!len2)
                die("%s: a link to segment %.*s, which has an empty sequence (Python: IndexError)", gfa_path,
                    (int)name2.n, (const char *)name2.s);

            char context1 = seq1[len1 - 1], context2 = seq2[0];
            size_t pos1 = len1 - 1, pos2 = 0;
            if (l->minus & 1) {
                context1 = complement(seq1[0]);
                if (!context1) continue;
                pos1 = 0;
            }
            if (l->minus & 2) {
                context2 = complement(seq2[len2 - 1]);
                if (!context2) continue;
                pos2 = len2 - 1;
            }
            if (context1 != 'C' || context2 != 'G') continue;

            const int isref1 = (g->flags[id1] & SEG_HG38) != 0, isref2 = (g->flags[id2] & SEG_HG38) != 0;
            int64_t position = 0;
            if (isref1 && isref2) {
                need_offset(g, id1, gfa_path);
                need_offset(g, id2, gfa_path);
                if (!same_chrom(g, id1, id2))
                    die("%s: the link from segment %.*s to segment %.*s joins two chromosomes of the reference "
                        "(Python: AssertionError)",
                        gfa_path, (int)name1.n, (const char *)name1.s, (int)name2.n, (const char *)name2.s);
                need_offset_number(g, id1, gfa_path);
                need_offset_number(g, id2, gfa_path);
                const int64_t hg38_pos1 = g->offset[id1] + (int64_t)pos1, hg38_pos2 = g->offset[id2] + (int64_t)pos2;
                position = hg38_pos1 < hg38_pos2 ? hg38_pos1 : hg38_pos2;
            }

            fprintf(out, "E%llu\t", edge_cpg_index);
            put_span(out, name1);
            fprintf(out, "\t%zu\t", pos1);
            put_span(out, name2);
            fprintf(out, "\t%zu\t", pos2);
            if (isref1 && isref2) {
                fputs("hg38", out);
                put_hg38_position(out, g, id1, position);
            } else fputs(isref1 || isref2 ? "SNV" : "SV", out);
            fputc('\n', out);
            edge_cpg_index++;
        }
    }

    out_close(out, out_path);
    simple_free(g);
}
