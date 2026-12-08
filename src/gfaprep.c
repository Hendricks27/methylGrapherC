/*
 * gfaprep.c -- what PrepareGenome does with the graph itself.
 *
 * Each function follows its Python counterpart statement by statement; the comments quote the
 * Python code where the behaviour is not obvious.
 */
#define _GNU_SOURCE
#include "gfaprep.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "pyio.h"
#include "pytext.h"
#include "util.h"

static void put(FILE *out, const void *data, size_t n)
{
    if (n) fwrite(data, 1, n, out);
}

/* ------------------------------------------------------------------------- */
/* gfa.add_lambda_genome_to_gfa                                               */
/* ------------------------------------------------------------------------- */

int64_t gfa_add_lambda(const char *igfa, const char *ogfa, const char *lambda_ref)
{
    /* if os.path.exists(ogfa) and os.path.samefile(igfa, ogfa): raise ValueError(...) */
    struct stat in_stat, out_stat;
    if (stat(ogfa, &out_stat) == 0) {
        if (stat(igfa, &in_stat) != 0) die("cannot open %s: %s", igfa, strerror(errno));
        if (in_stat.st_ino == out_stat.st_ino && in_stat.st_dev == out_stat.st_dev)
            die("Input and output GFA must be different files");
    }

    line_reader *in = lr_must_open(igfa, 0);
    FILE *out = out_open(ogfa);
    const unsigned char *line;
    size_t n;
    int terminated;

    if (!lambda_ref) {
        while (lr_must_next(in, &line, &n, &terminated) == 1) {
            put(out, line, n);
            if (terminated) fputc('\n', out);
        }
        lr_close(in);
        out_close(out, ogfa);
        return 0;
    }

    /* the sequence: every line that does not begin with ">", stripped, one after the other */
    strbuf lseq = {NULL, 0, 0};
    line_reader *lambda = lr_must_open(lambda_ref, 0);
    while (lr_must_next(lambda, &line, &n, &terminated) == 1) {
        if (n && line[0] == '>') continue;
        const span text = span_strip(line, n);
        sb_add(&lseq, text.s, text.n);
    }
    lr_close(lambda);

    char *what = xasprintf("%s: a segment name", igfa);
    fields f = {NULL, 0, 0};
    int64_t max_segid = 0;
    unsigned long long lineno = 0;
    while (lr_must_next(in, &line, &n, &terminated) == 1) {
        lineno++;
        if (n && line[0] == 'S') {
            /* rt, segID, seq, *tags = l.strip().split("\t"); max_segid = max(max_segid, int(segID)) */
            const span text = span_strip(line, n);
            split_tabs(&f, text.s, text.n);
            if (f.n < 3)
                die("%s: line %llu: a segment line with fewer than 3 fields (Python: ValueError)", igfa, lineno);
            int64_t segid;
            if (!py_int_field(f.f[1], what, &segid))
                die("%s: line %llu: the segment name is not a whole number, which adding the lambda genome needs "
                    "(Python: ValueError, invalid literal for int())", igfa, lineno);
            if (segid > max_segid) max_segid = segid;
        }
        put(out, line, n);
        if (terminated) fputc('\n', out);
    }
    lr_close(in);
    fields_free(&f);
    free(what);

    max_segid += 1;
    fprintf(out, "S\t%lld\t", (long long)max_segid);
    put(out, lseq.s, lseq.n);
    fprintf(out, "\nW\tLambdaPhage\t0\tlambdaphagegenome\t0\t%zu\t>%lld\n",
            utf8_count((const unsigned char *)lseq.s, lseq.n), (long long)max_segid);
    sb_free(&lseq);
    out_close(out, ogfa);
    return max_segid;
}

/* ------------------------------------------------------------------------- */
/* utility.gfa_converter                                                      */
/* ------------------------------------------------------------------------- */

void gfa_convert(const char *input_gfa, const char *output_prefix)
{
    static const char *const names[2] = {"C2T", "G2A"};
    static const char base_from[2] = {'C', 'G'}, base_to[2] = {'T', 'A'};
    strbuf seq = {NULL, 0, 0};

    for (int k = 0; k < 2; k++) {
        /* l[2].upper().replace(conversion[0], conversion[1]) for ASCII text */
        unsigned char map[256];
        for (int c = 0; c < 256; c++) map[c] = (unsigned char)((c >= 'a' && c <= 'z') ? c - 'a' + 'A' : c);
        map[(unsigned char)base_from[k]] = (unsigned char)base_to[k];
        map[(unsigned char)(base_from[k] - 'A' + 'a')] = (unsigned char)base_to[k];

        char *output = xasprintf("%s.%s.gfa", output_prefix, names[k]);
        FILE *out = out_open(output);
        line_reader *in = lr_must_open(input_gfa, name_is_gzip(input_gfa));
        const unsigned char *line;
        size_t n;
        int terminated;
        unsigned long long lineno = 0;
        while (lr_must_next(in, &line, &n, &terminated) == 1) {
            lineno++;
            /* l = l.strip().split('\t') ... '\t'.join(l) + '\n': the stripped line, the sequence of an S line changed */
            const span text = span_strip(line, n);
            if (text.n >= 1 && text.s[0] == 'S' && (text.n == 1 || text.s[1] == '\t')) {
                const unsigned char *const end = text.s + text.n;
                const unsigned char *tab1 = text.n > 1 ? text.s + 1 : NULL;
                const unsigned char *tab2 = tab1 ? memchr(tab1 + 1, '\t', (size_t)(end - tab1 - 1)) : NULL;
                if (!tab2)
                    die("%s: line %llu: a segment line with fewer than 3 fields (Python: IndexError)", input_gfa, lineno);
                const unsigned char *from = tab2 + 1;
                const unsigned char *to = memchr(from, '\t', (size_t)(end - from));
                if (!to) to = end;
                const size_t len = (size_t)(to - from);
                seq.n = 0;
                sb_reserve(&seq, len);
                unsigned char seen = 0;
                for (size_t i = 0; i < len; i++) {
                    seen |= from[i];
                    seq.s[i] = (char)map[from[i]];
                }
                if (seen & 0x80)
                    unsupported("%s: line %llu: a segment sequence with characters outside ASCII", input_gfa, lineno);
                put(out, text.s, (size_t)(from - text.s));
                put(out, seq.s, len);
                put(out, to, (size_t)(end - to));
            } else put(out, text.s, text.n);
            fputc('\n', out);
        }
        lr_close(in);
        out_close(out, output);
        free(output);
    }
    sb_free(&seq);
}

/* ------------------------------------------------------------------------- */
/* GraphicalFragmentAssemblyMemory                                            */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint32_t child;  /* cID */
    uint32_t next;   /* the next link of the same parent, or STRTAB_NONE */
    uint32_t strand; /* twice the number of the text s1 + s2, plus 1 for the cigar "0M" (0: "*") */
} gfa_link;

struct gfa_memory {
    char *path; /* _original_gfa_path */
    char *header; /* _header */
    size_t header_len;

    strtab names; /* the keys of _segment, numbered in the order of the dict */
    /* for every segment: [seq, tags, links, parent_links_count] (the tags are not kept) */
    uint64_t *seq_start, *seq_len;
    uint32_t *first, *last; /* its links, in the order they were appended */
    uint32_t *nlinks;
    uint32_t *parents;
    size_t seg_cap;

    char *seqs;
    size_t seqs_len, seqs_cap;
    gfa_link *links;
    size_t nlink, link_cap;
    strtab strands; /* the different texts s1 + s2 */
};

static void segments_reserve(gfa_memory *g, size_t count)
{
    if (count <= g->seg_cap) return;
    size_t cap = g->seg_cap ? g->seg_cap : 1024;
    while (cap < count) cap *= 2;
    g->seq_start = xrealloc(g->seq_start, cap * sizeof(uint64_t));
    g->seq_len = xrealloc(g->seq_len, cap * sizeof(uint64_t));
    g->first = xrealloc(g->first, cap * sizeof(uint32_t));
    g->last = xrealloc(g->last, cap * sizeof(uint32_t));
    g->nlinks = xrealloc(g->nlinks, cap * sizeof(uint32_t));
    g->parents = xrealloc(g->parents, cap * sizeof(uint32_t));
    g->seg_cap = cap;
}

gfa_memory *gfa_memory_parse(const char *path)
{
    gfa_memory *g = xmalloc(sizeof *g);
    memset(g, 0, sizeof *g);
    g->path = xstrdup(path);
    g->header = xstrdup("");
    strtab_init(&g->names);
    strtab_init(&g->strands);

    line_reader *in = lr_must_open(path, 0);
    fields f = {NULL, 0, 0};
    strbuf strand = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(in, &line, &n, &terminated) == 1) {
        lineno++;
        /* if l[0] not in "HSL": continue */
        if (!n || (line[0] != 'H' && line[0] != 'S' && line[0] != 'L')) continue;
        const span text = span_strip(line, n);
        split_tabs(&f, text.s, text.n);
        const span rt = f.f[0];

        if (span_is(rt, "H")) {
            /* self._header = "\t".join(l[1:]) */
            const size_t len = f.n > 1 ? (size_t)(text.s + text.n - f.f[1].s) : 0;
            free(g->header);
            g->header = xmalloc(len + 1);
            if (len) memcpy(g->header, f.f[1].s, len);
            g->header[len] = 0;
            g->header_len = len;
        } else if (span_is(rt, "S")) {
            /* rt, segID, seq, *tags = l; self._segment[segID] = [seq, tags, [], 0] */
            if (f.n < 3) die("%s: line %llu: a segment line with fewer than 3 fields (Python: ValueError)", path, lineno);
            const uint32_t id = strtab_intern(&g->names, f.f[1].s, f.f[1].n, NULL);
            segments_reserve(g, g->names.count);
            const size_t len = f.f[2].n;
            if (g->seqs_len + len > g->seqs_cap) {
                size_t cap = g->seqs_cap ? g->seqs_cap : (1u << 20);
                while (cap < g->seqs_len + len) cap *= 2;
                g->seqs = xrealloc(g->seqs, cap);
                g->seqs_cap = cap;
            }
            if (len) memcpy(g->seqs + g->seqs_len, f.f[2].s, len);
            g->seq_start[id] = g->seqs_len;
            g->seq_len[id] = len;
            g->seqs_len += len;
            g->first[id] = g->last[id] = STRTAB_NONE; /* a segment defined again starts without links */
            g->nlinks[id] = 0;
            g->parents[id] = 0;
        } else if (span_is(rt, "L")) {
            /* rt, pID, s1, cID, s2, cigar, *tags = l */
            if (f.n < 6) die("%s: line %llu: a link line with fewer than 6 fields (Python: ValueError)", path, lineno);
            const span cigar = f.f[5];
            const int zero_m = span_is(cigar, "0M");
            if (!zero_m && !span_is(cigar, "*"))
                die("%s: line %llu: %.*s is not supported, only blunt ends are supported (Python: NotBluntEndLink)", path,
                    lineno, (int)(cigar.n > 200 ? 200 : cigar.n), (const char *)cigar.s);
            /* self._segment[pID][2].append([cID, s1 + s2, cigar]); self._segment[cID][3] += 1 */
            const uint32_t parent = strtab_find(&g->names, f.f[1].s, f.f[1].n);
            const uint32_t child = strtab_find(&g->names, f.f[3].s, f.f[3].n);
            if (parent == STRTAB_NONE || child == STRTAB_NONE) {
                const span missing = parent == STRTAB_NONE ? f.f[1] : f.f[3];
                die("%s: line %llu: a link of segment %.*s, which no segment line before it defines (Python: KeyError)",
                    path, lineno, (int)(missing.n > 200 ? 200 : missing.n), (const char *)missing.s);
            }
            strand.n = 0;
            sb_add(&strand, f.f[2].s, f.f[2].n);
            sb_add(&strand, f.f[4].s, f.f[4].n);
            const uint32_t strand_id = strtab_intern(&g->strands, strand.s, strand.n, NULL);
            if (strand_id >= (1u << 31)) unsupported("%s: too many different link orientations", path);
            if (g->nlink >= UINT32_MAX - 2) unsupported("%s: more than %u links", path, UINT32_MAX - 2);
            if (g->nlink == g->link_cap) {
                g->link_cap = g->link_cap ? g->link_cap * 2 : 1024;
                g->links = xrealloc(g->links, g->link_cap * sizeof(gfa_link));
            }
            const uint32_t at = (uint32_t)g->nlink++;
            g->links[at].child = child;
            g->links[at].next = STRTAB_NONE;
            g->links[at].strand = strand_id * 2 + (uint32_t)zero_m;
            if (g->last[parent] == STRTAB_NONE) g->first[parent] = at;
            else g->links[g->last[parent]].next = at;
            g->last[parent] = at;
            g->nlinks[parent]++;
            g->parents[child]++;
        }
    }
    lr_close(in);
    fields_free(&f);
    sb_free(&strand);
    return g;
}

void gfa_memory_free(gfa_memory *g)
{
    if (!g) return;
    free(g->path);
    free(g->header);
    strtab_free(&g->names);
    strtab_free(&g->strands);
    free(g->seq_start);
    free(g->seq_len);
    free(g->first);
    free(g->last);
    free(g->nlinks);
    free(g->parents);
    free(g->seqs);
    free(g->links);
    free(g);
}

/* ------------------------------------------------------------------------- */
/* get_replacement_SNV                                                        */
/* ------------------------------------------------------------------------- */

/*
 * `c_seq in replacement_snv` with replacement_snv = base1 + base2: -1 if the sequence of the
 * segment is not a piece of it; otherwise 0 for "", 1 for base1, 2 for base2, 3 for base1 + base2.
 */
static int snv_kind(const gfa_memory *g, uint32_t seg, char base1, char base2)
{
    const char *s = g->seqs + g->seq_start[seg];
    switch (g->seq_len[seg]) {
    case 0: return 0;
    case 1: return s[0] == base1 ? 1 : s[0] == base2 ? 2 : -1;
    case 2: return (s[0] == base1 && s[1] == base2) ? 3 : -1;
    default: return -1;
    }
}

/* replacement[key] = value: a key that is there already keeps its place */
static void replacement_set(gfa_replacement *r, uint32_t key, uint32_t value)
{
    if (r->target[key] == STRTAB_NONE) {
        if (r->count == r->cap) {
            r->cap = r->cap ? r->cap * 2 : 256;
            r->key = xrealloc(r->key, r->cap * sizeof(uint32_t));
        }
        r->key[r->count++] = key;
    }
    r->target[key] = value;
}

void gfa_memory_replacement(const gfa_memory *g, char base1, char base2, gfa_replacement *out)
{
    const size_t nseg = g->names.count;
    out->target = xmalloc((nseg ? nseg : 1) * sizeof(uint32_t));
    for (size_t i = 0; i < nseg; i++) out->target[i] = STRTAB_NONE;
    out->key = NULL;
    out->count = out->cap = 0;
    const uint32_t forward = strtab_find(&g->strands, "++", 2);

    for (uint32_t seg = 0; seg < nseg; seg++) {
        if (g->nlinks[seg] < 2) continue;

        /* potential_children_link: only its first two entries matter, and how many there are */
        uint32_t potential[2] = {0, 0};
        int kind[2] = {0, 0};
        size_t npotential = 0;
        for (uint32_t at = g->first[seg]; at != STRTAB_NONE; at = g->links[at].next) {
            const uint32_t child = g->links[at].child;
            if (g->parents[child] != 1) continue;
            if (g->nlinks[child] != 1) continue;
            const int k = snv_kind(g, child, base1, base2);
            if (k < 0) continue;
            if (npotential < 2) {
                potential[npotential] = child;
                kind[npotential] = k;
            }
            npotential++;
        }
        if (npotential != 2) continue;

        /* candidate[snv] = [(cID, grandchild), ...]; only candidate[base1] and candidate[base2] are used */
        uint32_t child1[2], grand1[2], child2[2], grand2[2];
        int n1 = 0, n2 = 0;
        for (int i = 0; i < 2; i++) {
            const gfa_link *grandchild = &g->links[g->first[potential[i]]];
            if ((grandchild->strand >> 1) != forward) continue; /* grandchildrenlink[1] != "++" */
            if (kind[i] == 1) {
                child1[n1] = potential[i];
                grand1[n1++] = grandchild->child;
            } else if (kind[i] == 2) {
                child2[n2] = potential[i];
                grand2[n2++] = grandchild->child;
            }
        }
        for (int i = 0; i < n1; i++)
            for (int j = 0; j < n2; j++)
                if (grand1[i] == grand2[j]) replacement_set(out, child2[j], child1[i]);
    }
}

void gfa_replacement_free(gfa_replacement *r)
{
    free(r->target);
    free(r->key);
    r->target = r->key = NULL;
    r->count = r->cap = 0;
}

/* ------------------------------------------------------------------------- */
/* write_converted                                                            */
/* ------------------------------------------------------------------------- */

/* One node of a walk: the direction sign (0 if there is none) and the name, replaced if the table has it. */
static void walk_node(strbuf *out, const gfa_memory *g, const gfa_replacement *rep, char direction,
                      const unsigned char *name, size_t n)
{
    if (direction) sb_addc(out, direction);
    if (rep->count) {
        const uint32_t seg = strtab_find(&g->names, name, n);
        if (seg != STRTAB_NONE && rep->target[seg] != STRTAB_NONE) {
            const span to = strtab_key(&g->names, rep->target[seg]);
            sb_add(out, to.s, to.n);
            return;
        }
    }
    sb_add(out, name, n);
}

void gfa_memory_write_converted(const gfa_memory *g, const char *output, char base1, char base2,
                                const gfa_replacement *rep)
{
    FILE *out = out_open(output);
    fputs("H\t", out);
    put(out, g->header, g->header_len);
    fputc('\n', out);

    strbuf text = {NULL, 0, 0};
    const size_t nseg = g->names.count;
    for (uint32_t seg = 0; seg < nseg; seg++) {
        if (rep->target[seg] != STRTAB_NONE) continue;
        const span name = strtab_key(&g->names, seg);
        /* f.write(f"S\t{segID}\t{seq}\t{tags}\n") with seq.replace(base1, base2) and no tags */
        const size_t len = g->seq_len[seg];
        const char *seq = g->seqs + g->seq_start[seg];
        text.n = 0;
        sb_reserve(&text, len);
        for (size_t i = 0; i < len; i++) text.s[i] = seq[i] == base1 ? base2 : seq[i];
        fputs("S\t", out);
        put(out, name.s, name.n);
        fputc('\t', out);
        put(out, text.s, len);
        fputs("\t\n", out);

        for (uint32_t at = g->first[seg]; at != STRTAB_NONE; at = g->links[at].next) {
            const gfa_link *l = &g->links[at];
            if (rep->target[l->child] != STRTAB_NONE) continue;
            /* s1 = s1s2[0]; s2 = s1s2[1]: the first two characters of s1 + s2 */
            const span strand = strtab_key(&g->strands, l->strand >> 1);
            const size_t k1 = utf8_first(strand.s, strand.n);
            const size_t k2 = utf8_first(strand.s + k1, strand.n - k1);
            if (!k1 || !k2) {
                fflush(out);
                die("%s: a link of segment %.*s has no two orientation signs (Python: IndexError)", g->path,
                    (int)(name.n > 200 ? 200 : name.n), (const char *)name.s);
            }
            const span child = strtab_key(&g->names, l->child);
            fputs("L\t", out);
            put(out, name.s, name.n);
            fputc('\t', out);
            put(out, strand.s, k1);
            fputc('\t', out);
            put(out, child.s, child.n);
            fputc('\t', out);
            put(out, strand.s + k1, k2);
            fputs((l->strand & 1) ? "\t0M\n" : "\t*\n", out);
        }
    }

    /* the walks, from the file the graph was read from */
    line_reader *in = lr_must_open(g->path, 0);
    fields f = {NULL, 0, 0};
    const unsigned char *line;
    size_t n;
    int terminated;
    unsigned long long lineno = 0;
    while (lr_must_next(in, &line, &n, &terminated) == 1) {
        lineno++;
        if (!n || line[0] != 'W') continue; /* if l[0] not in "W": continue */
        const span stripped = span_strip(line, n);
        split_tabs(&f, stripped.s, stripped.n);
        if (f.n < 7) {
            fflush(out);
            die("%s: line %llu: a walk line with fewer than 7 fields (Python: IndexError)", g->path, lineno);
        }
        const span walk = f.f[6];
        /*
         * for c in walk: a sign begins a node; the node before it is kept only if it has both a
         * sign and a name. The last node is kept whatever it has.
         */
        text.n = 0;
        char direction = 0;
        size_t name_from = 0;
        for (size_t i = 0; i < walk.n; i++) {
            const unsigned char c = walk.s[i];
            if (c != '>' && c != '<') continue;
            if (direction && i > name_from) walk_node(&text, g, rep, direction, walk.s + name_from, i - name_from);
            direction = (char)c;
            name_from = i + 1;
        }
        walk_node(&text, g, rep, direction, walk.s + name_from, walk.n - name_from);

        /* replaced_gfa_file.write("\t".join(l) + "\n") */
        put(out, stripped.s, (size_t)(walk.s - stripped.s));
        put(out, text.s, text.n);
        put(out, walk.s + walk.n, (size_t)(stripped.s + stripped.n - (walk.s + walk.n)));
        fputc('\n', out);
    }
    lr_close(in);
    fields_free(&f);
    sb_free(&text);
    out_close(out, output);
}

/* ------------------------------------------------------------------------- */
/* the replacement table as JSON                                              */
/* ------------------------------------------------------------------------- */

static void json_dict(FILE *out, const gfa_memory *g, const gfa_replacement *r)
{
    if (!r->count) {
        fputs("{}", out);
        return;
    }
    strbuf item = {NULL, 0, 0};
    fputs("{\n", out);
    for (size_t i = 0; i < r->count; i++) {
        const span key = strtab_key(&g->names, r->key[i]);
        const span value = strtab_key(&g->names, r->target[r->key[i]]);
        item.n = 0;
        sb_adds(&item, "        ");
        json_add_string(&item, key.s, key.n);
        sb_adds(&item, ": ");
        json_add_string(&item, value.s, value.n);
        sb_adds(&item, i + 1 < r->count ? ",\n" : "\n");
        put(out, item.s, item.n);
    }
    fputs("    }", out);
    sb_free(&item);
}

void gfa_replacement_json(const gfa_memory *g, const char *path, const gfa_replacement *ct, const gfa_replacement *ga)
{
    FILE *out = out_open(path);
    fputs("{\n    \"CT\": ", out);
    json_dict(out, g, ct);
    fputs(",\n    \"GA\": ", out);
    json_dict(out, g, ga);
    fputs("\n}", out);
    out_close(out, path);
}
