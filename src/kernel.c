/*
 * kernel.c -- the computing kernel of the MethylCall step (the kernel of mgcall).
 *
 * It computes exactly what methylGrapher's pure-Python MethylCall (mcall.py,
 * "the reference implementation" below) computes: alignment filtering,
 * methylation calls, cytosine genotyping pile-up. But
 *
 *   - every worker thread reads its own byte range of alignment.gaf, so no
 *     alignment is ever pickled through a queue;
 *   - the graph is held once, as one flat byte array plus an offset table,
 *     and only the few bases an alignment touches are looked at;
 *   - calls are spilled as compact binary records partitioned by graph
 *     coordinate and aggregated bucket by bucket.
 *
 * Determinism: genotype evidence is piled up in the order the read pairs
 * appear in alignment.gaf (the order the reference implementation sees with a
 * single MCall worker), independent of the number of threads.
 *
 * Anything the kernel does not reproduce bit for bit (non-numeric segment
 * names, malformed records, ...) makes it stop with MG_EUNSUPPORTED; it never
 * guesses.
 *
 * This file is methylGrapher's src/fastcall.c with its interface moved to
 * kernel.h. Keep the two in step: the logic here was validated line for line
 * against the Python implementation.
 *
 * Must be compiled with -ffp-contract=off (see the Makefile): the genotype
 * likelihoods are plain IEEE double products, one multiplication at a time.
 */
#define _GNU_SOURCE
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>
/* SSE2 shortcuts for scanning bytes; the plain loops next to them do the same on any machine
   (build with -DMG_NO_SIMD to use only those). */
#if defined(__SSE2__) && !defined(MG_NO_SIMD)
#include <emmintrin.h>
#define MG_SSE2 1
#endif

#include "kernel.h"

/* The program this kernel is built into: its name in messages and in the names of temporary files. */
#ifndef MG_PROGRAM_NAME
#define MG_PROGRAM_NAME "mgcall"
#endif

#define MG_ABI_VERSION 4 /* raised whenever the interface or the behaviour callers rely on changes */

#define INVALID_ID 0xFFFFFFFFu
#define MAX_FIELDS 4096
#define MAX_PATH_NODES (1u << 20)
#define MAX_ALN_LEN (1u << 26)
#define MAX_RECORD_LEN ((size_t)1 << 30) /* an alignment record; offsets inside one are kept in 32 bits */

enum { STREAM_M = 0, STREAM_G = 1 };

_Static_assert(sizeof(mg_site) == 48, "mg_site has an unexpected layout");

typedef struct {
    uint32_t chunk;
    uint32_t tid;
    uint64_t off;
    uint32_t len;
    uint32_t bucket;
} blockref;

typedef struct mg_ctx {
    int nthreads;
    int discard_multimapped, cg_only, do_gcall;
    int64_t min_identity, min_mapq, phred_min, cov_threshold; /* the caller keeps them within +-10^18 */
    int text_utf8; /* how Python would decode the GFA: 1 strict UTF-8, 0 unknown (only ASCII is accepted) */

    /* segment store */
    uint32_t max_id;
    uint64_t nseg;
    uint64_t *seg_off; /* max_id + 2 entries; length(id) = seg_off[id+1] - seg_off[id] */
    uint32_t *eff;     /* max_id + 1 entries; id actually used for a path node, INVALID_ID if unknown */
    uint8_t *seq;
    uint64_t total_len;

    /* partitioning of graph coordinates */
    int shift;
    uint32_t nbuckets;
    int tune_shift;           /* 0: choose automatically */
    uint64_t tune_chunk_size; /* 0: choose automatically */
    uint64_t tune_pass_bytes; /* 0: about 1 GiB of records per reduce pass */
    int survey;               /* list unsupported alignment records instead of stopping at the first */
    atomic_ullong n_unsupported;

    /* spill files (one per map thread) and their block index */
    char tmp_dir[4096];
    int *spill_fd;
    blockref *blocks[2];
    uint64_t nblocks[2];
    uint64_t *bucket_start[2];
    uint64_t spill_bytes[2];
    uint64_t nevents[2];

    /* reduce: the records are read back in passes over consecutive buckets, see plan_pass() */
    uint8_t *pass_buf;      /* the records of the buckets of the current pass */
    size_t pass_cap;
    uint64_t *block_pos;    /* per block of the stream: where it starts in pass_buf */
    struct slice *slices;   /* the pieces of the temporary files that make up the pass */
    size_t nslices, capslices;
    struct ordrec *pord;
    size_t cappord;
    uint32_t pass_b0, pass_b1;

    /* map bookkeeping */
    const char *gaf_path;
    uint64_t gaf_size;
    uint64_t chunk_size;
    uint64_t nchunks;
    atomic_ullong next_item;
    uint64_t n_aligned, n_multimapped, n_lowconf, n_skipped, n_groups;

    /* reduce-g results */
    mg_site **recs;
    uint64_t *nrecs;
    const double *phred_prob; /* error probability per quality character, from utility.phred_to_prob */
    double phred_comp[128];   /* 1 - that */

    /* reduce-m state */
    const uint64_t *excl;
    uint64_t nexcl;
    const uint32_t *ratio_off;
    const char *ratio_blob;
    uint32_t ratio_max;
    mg_ratio_cb ratio_cb;
    int out_fd;
    char **out_buf;       /* text of a finished bucket, until it is written */
    size_t *out_len;
    uint64_t *out_off;    /* its place in the output file, known once all earlier buckets are finished */
    uint8_t *out_done;
    uint8_t *out_wr;
    uint32_t off_next;    /* first bucket without a file offset yet */
    uint64_t off_cur;
    uint32_t wr_next;     /* next bucket to hand to a writer */
    uint32_t out_written; /* all buckets before this one are on disk */
    pthread_mutex_t out_mu;
    pthread_cond_t out_cv;
    atomic_ullong out_lines;

    /* gfa load state */
    const char *gfa_path;
    uint64_t gfa_size;
    uint64_t gfa_chunk;
    uint64_t gfa_nchunks;
    struct gfa_chunk_res *gfa_res;

    /* error state */
    atomic_int err;
    pthread_mutex_t err_mu;
    char errmsg[1024];

    double t_gfa, t_map, t_reduce_g, t_reduce_m;         /* wall seconds per phase */
    double cpu_gfa, cpu_map, cpu_reduce_g, cpu_reduce_m; /* CPU seconds per phase, all threads */
    double sys_gfa, sys_map, sys_reduce_g, sys_reduce_m; /* of which in the kernel (mostly file I/O) */
} mg_ctx;

/* ------------------------------------------------------------------------- */
/* small helpers                                                              */
/* ------------------------------------------------------------------------- */

static uint8_t g_comp[256];    /* sequence_reverse_complement: ACGTN <-> TGCAN, rest unchanged */
static uint8_t g_altcomp[256]; /* atcg_complement_dict.get(base, "N") */
static uint8_t g_cls[256];     /* 0 ordinary byte, 1 tab, 2 space, 3 not handled by the kernel */
static uint8_t g_iscg[256];    /* 1 for C and G */
static uint8_t g_ctx_g[256];   /* context lookup: 0 outside the path, 1 for G, 2 otherwise */
static uint8_t g_ctx_c[256];   /* same with C */
static pthread_once_t g_once = PTHREAD_ONCE_INIT;

/*
 * Context of a cytosine from the next two bases on its strand, each classified as above:
 * 0 CG, 1 CHG, 2 CHH, 3 U (the path ends before the context is known).
 */
static const uint8_t CONTEXT[9] = {3, 3, 3, 0, 0, 0, 3, 1, 2};

static void init_tables(void)
{
    for (int i = 0; i < 256; i++) {
        g_comp[i] = (uint8_t)i;
        g_altcomp[i] = 'N';
        g_cls[i] = (i < 0x20 || i >= 0x7f) ? 3 : 0;
        g_iscg[i] = (i == 'C' || i == 'G');
        g_ctx_g[i] = i == 0 ? 0 : (i == 'G' ? 1 : 2);
        g_ctx_c[i] = i == 0 ? 0 : (i == 'C' ? 1 : 2);
    }
    g_comp['A'] = 'T'; g_comp['T'] = 'A'; g_comp['C'] = 'G'; g_comp['G'] = 'C'; g_comp['N'] = 'N';
    g_altcomp['A'] = 'T'; g_altcomp['T'] = 'A'; g_altcomp['C'] = 'G'; g_altcomp['G'] = 'C'; g_altcomp['N'] = 'N';
    g_cls['\t'] = 1;
    g_cls[' '] = 2;
}

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static double cpu_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static double sys_sec(void)
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return (double)ru.ru_stime.tv_sec + (double)ru.ru_stime.tv_usec * 1e-6;
}

static int mg_fail(mg_ctx *c, int code, const char *fmt, ...)
{
    pthread_mutex_lock(&c->err_mu);
    if (!atomic_load(&c->err)) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(c->errmsg, sizeof c->errmsg, fmt, ap);
        va_end(ap);
        atomic_store(&c->err, code);
    }
    pthread_mutex_unlock(&c->err_mu);
    return -1;
}

static int mg_oom(mg_ctx *c, size_t n)
{
    return mg_fail(c, MG_ESYS, "out of memory (requested %zu bytes)", n);
}

/*
 * Called when a worker gives up. Every such place records its reason first, and then this does
 * nothing (only the first error is kept); should one ever forget, the run still cannot pass for
 * a success.
 */
static void no_silent_stop(mg_ctx *c)
{
    mg_fail(c, MG_ESYS, "internal error: a worker stopped without giving a reason");
}

/*
 * Large tables that are accessed at random (graph sequence, offset tables, counters). Backing
 * them with huge pages saves about a quarter of the CPU time, but on a machine whose memory is
 * fragmented the kernel can spend longer assembling the pages than is gained, and the run is
 * usually limited by file I/O anyway. So it is opt-in, see mg_set_hugepages().
 */
static int g_hugepages = 0;

static void *big_alloc(size_t n)
{
    const size_t align = (size_t)2 << 20;
    void *p = NULL;
    if (!g_hugepages || n < align) return malloc(n ? n : 1);
    if (posix_memalign(&p, align, (n + align - 1) & ~(align - 1)) != 0) return NULL;
#ifdef MADV_HUGEPAGE
    madvise(p, n, MADV_HUGEPAGE);
#endif
    return p;
}

/* Grow *p (elements of size esz) so that it can hold `need` elements. */
static int grow(mg_ctx *c, void *pp, size_t *cap, size_t need, size_t esz)
{
    if (need <= *cap) return 0;
    size_t ncap = *cap ? *cap : 64;
    while (ncap < need) ncap += ncap / 2 + 16;
    void *np = realloc(*(void **)pp, ncap * esz);
    if (!np) return mg_oom(c, ncap * esz);
    *(void **)pp = np;
    *cap = ncap;
    return 0;
}

static int pread_full(mg_ctx *c, int fd, void *buf, size_t n, uint64_t off)
{
    uint8_t *p = buf;
    while (n) {
        ssize_t r = pread(fd, p, n, (off_t)off);
        if (r < 0) {
            if (errno == EINTR) continue;
            return mg_fail(c, MG_ESYS, "read failed: %s", strerror(errno));
        }
        if (r == 0) return mg_fail(c, MG_ESYS, "unexpected end of file while reading");
        p += r; n -= (size_t)r; off += (uint64_t)r;
    }
    return 0;
}

static int pwrite_full(mg_ctx *c, int fd, const void *buf, size_t n, uint64_t off)
{
    const uint8_t *p = buf;
    while (n) {
        ssize_t r = pwrite(fd, p, n, (off_t)off);
        if (r < 0) {
            if (errno == EINTR) continue;
            return mg_fail(c, MG_ESYS, "write failed: %s", strerror(errno));
        }
        p += r; n -= (size_t)r; off += (uint64_t)r;
    }
    return 0;
}

/*
 * Size of an input file. Only regular files are taken: a pipe or a device has no size to split
 * into byte ranges and can be read only once, so it is refused untouched.
 * Nothing is opened here. Returns 0, or -1 with the error set.
 */
static int input_size(mg_ctx *c, const char *path, uint64_t *size)
{
    struct stat st;
    if (stat(path, &st) < 0) return mg_fail(c, MG_ESYS, "cannot open %s: %s", path, strerror(errno));
    if (!S_ISREG(st.st_mode)) return mg_fail(c, MG_EUNSUPPORTED, "%s is not a regular file", path);
    *size = (uint64_t)st.st_size;
    return 0;
}

/*
 * The byte ranges the threads read were laid out from the size stat() reported. Some files hold
 * more than that (files in /proc report 0, a file that is still being written grows), and Python
 * simply reads to the end. So once everything is read, one more byte is asked for: if there is
 * one, the input is not what was processed and the run is refused.
 */
static int check_input_end(mg_ctx *c, const char *path, uint64_t size)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) return mg_fail(c, MG_ESYS, "cannot open %s: %s", path, strerror(errno));
    uint8_t byte;
    ssize_t r;
    do { r = pread(fd, &byte, 1, (off_t)size); } while (r < 0 && errno == EINTR);
    const int e = errno;
    close(fd);
    if (r < 0) return mg_fail(c, MG_ESYS, "read failed: %s", strerror(e));
    if (r > 0) return mg_fail(c, MG_EUNSUPPORTED, "%s holds more data than the size the system reports for it", path);
    return 0;
}

/* Every reader thread uses its own descriptor, so each one gets its own read-ahead state. */
static int open_input(mg_ctx *c, const char *path)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) { mg_fail(c, MG_ESYS, "cannot open %s: %s", path, strerror(errno)); return -1; }
#ifdef POSIX_FADV_SEQUENTIAL
    posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
    return fd;
}

static int run_threads(mg_ctx *c, void *(*fn)(void *), void *args, size_t argsz)
{
    int n = c->nthreads;
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)n);
    if (!th) return mg_oom(c, sizeof(pthread_t) * (size_t)n);
    int started = 0;
    for (int i = 0; i < n; i++) {
        if (pthread_create(&th[i], NULL, fn, (char *)args + (size_t)i * argsz) != 0) {
            mg_fail(c, MG_ESYS, "cannot start worker thread: %s", strerror(errno));
            break;
        }
        started++;
    }
    for (int i = 0; i < started; i++) pthread_join(th[i], NULL);
    free(th);
    return atomic_load(&c->err) ? -1 : 0;
}

/* ------------------------------------------------------------------------- */
/* line reader over a byte range of a file                                    */
/* ------------------------------------------------------------------------- */

enum { RA_IDLE = 0, RA_BUSY, RA_READY, RA_FAILED };

typedef struct {
    mg_ctx *c;
    int fd;
    uint64_t fsize;
    uint8_t *buf;
    size_t cap;
    uint64_t base; /* file offset of buf[0] */
    size_t len;
    size_t pos;
    size_t rd;

    /* Read-ahead: a helper thread fetches the next piece of the file while the owner is busy
       with the current one, so the owner rarely has to wait for the file system. */
    int ra_started;
    pthread_t ra_thread;
    pthread_mutex_t ra_mu;
    pthread_cond_t ra_cv;
    uint8_t *ra_buf;
    uint64_t ra_off;
    size_t ra_len;
    int ra_state;
    int ra_quit;
    uint64_t ra_limit; /* nothing is fetched ahead at or beyond this offset */
} lreader;

static void *lr_ra_main(void *arg)
{
    lreader *r = arg;
    pthread_mutex_lock(&r->ra_mu);
    for (;;) {
        while (r->ra_state != RA_BUSY && !r->ra_quit) pthread_cond_wait(&r->ra_cv, &r->ra_mu);
        if (r->ra_quit) break;
        const uint64_t off = r->ra_off;
        const size_t n = r->ra_len;
        pthread_mutex_unlock(&r->ra_mu);
        int rc = pread_full(r->c, r->fd, r->ra_buf, n, off);
        pthread_mutex_lock(&r->ra_mu);
        r->ra_state = rc < 0 ? RA_FAILED : RA_READY;
        pthread_cond_broadcast(&r->ra_cv);
    }
    pthread_mutex_unlock(&r->ra_mu);
    return NULL;
}

static int lr_init(lreader *r, mg_ctx *c, int fd, uint64_t fsize, size_t rd)
{
    r->c = c; r->fd = fd; r->fsize = fsize; r->rd = rd;
    r->cap = rd + 65536;
    r->buf = malloc(r->cap);
    r->base = 0; r->len = 0; r->pos = 0;
    if (!r->buf) return mg_oom(c, r->cap);
    r->ra_started = 0; r->ra_state = RA_IDLE; r->ra_quit = 0; r->ra_limit = fsize;
    r->ra_buf = malloc(rd);
    if (r->ra_buf) {
        pthread_mutex_init(&r->ra_mu, NULL);
        pthread_cond_init(&r->ra_cv, NULL);
        if (pthread_create(&r->ra_thread, NULL, lr_ra_main, r) == 0) {
            r->ra_started = 1;
        } else {
            /* no helper: plain synchronous reads */
            pthread_mutex_destroy(&r->ra_mu);
            pthread_cond_destroy(&r->ra_cv);
        }
    }
    return 0;
}

static void lr_close(lreader *r)
{
    if (r->ra_started) {
        pthread_mutex_lock(&r->ra_mu);
        r->ra_quit = 1;
        pthread_cond_broadcast(&r->ra_cv);
        pthread_mutex_unlock(&r->ra_mu);
        pthread_join(r->ra_thread, NULL);
        pthread_mutex_destroy(&r->ra_mu);
        pthread_cond_destroy(&r->ra_cv);
        r->ra_started = 0;
    }
    free(r->ra_buf); r->ra_buf = NULL;
    free(r->buf); r->buf = NULL;
}

static void lr_seek(lreader *r, uint64_t off)
{
    r->base = off; r->len = 0; r->pos = 0;
}

/* Drop consumed bytes and append the next piece of the file. Returns bytes added, 0 at EOF, -1 on error. */
static ssize_t lr_fill(lreader *r)
{
    if (r->pos > 0) {
        memmove(r->buf, r->buf + r->pos, r->len - r->pos);
        r->base += r->pos; r->len -= r->pos; r->pos = 0;
    }
    uint64_t foff = r->base + r->len;
    if (foff >= r->fsize) return 0;
    size_t want = r->rd;
    if (foff + want > r->fsize) want = (size_t)(r->fsize - foff);
    if (r->len + want > r->cap) {
        size_t ncap = r->cap * 2;
        if (ncap < r->len + want) ncap = r->len + want;
        uint8_t *nb = realloc(r->buf, ncap);
        if (!nb) return mg_oom(r->c, ncap);
        r->buf = nb; r->cap = ncap;
    }

    size_t got = 0;
    if (r->ra_started) {
        /* take what the helper fetched if it is the piece needed now (not after a seek) */
        pthread_mutex_lock(&r->ra_mu);
        while (r->ra_state == RA_BUSY) pthread_cond_wait(&r->ra_cv, &r->ra_mu);
        const int failed = r->ra_state == RA_FAILED;
        if (r->ra_state == RA_READY && r->ra_off == foff && r->ra_len <= want) {
            memcpy(r->buf + r->len, r->ra_buf, r->ra_len);
            got = r->ra_len;
        }
        r->ra_state = RA_IDLE;
        pthread_mutex_unlock(&r->ra_mu);
        if (failed) return -1;
    }
    if (!got) {
        if (pread_full(r->c, r->fd, r->buf + r->len, want, foff) < 0) return -1;
        got = want;
    }
    r->len += got;

    if (r->ra_started) {
        const uint64_t next = foff + got, lim = r->ra_limit < r->fsize ? r->ra_limit : r->fsize;
        if (next < lim) {
            pthread_mutex_lock(&r->ra_mu);
            r->ra_off = next;
            r->ra_len = lim - next < r->rd ? (size_t)(lim - next) : r->rd;
            r->ra_state = RA_BUSY;
            pthread_cond_broadcast(&r->ra_cv);
            pthread_mutex_unlock(&r->ra_mu);
        }
    }
    return (ssize_t)got;
}

/* Next line without its '\n'. Returns 1, 0 at EOF, -1 on error. The pointer stays valid until the next call. */
static int lr_line(lreader *r, uint8_t **line, size_t *n, uint64_t *off)
{
    size_t scan = r->pos;
    for (;;) {
        uint8_t *nl = memchr(r->buf + scan, '\n', r->len - scan);
        if (nl) {
            *line = r->buf + r->pos;
            *n = (size_t)(nl - *line);
            *off = r->base + r->pos;
            r->pos = (size_t)(nl - r->buf) + 1;
            return 1;
        }
        size_t tail = r->len - r->pos;
        ssize_t got = lr_fill(r);
        if (got < 0) return -1;
        if (got == 0) {
            if (tail == 0) return 0;
            *line = r->buf; *n = tail; *off = r->base; r->pos = r->len;
            return 1;
        }
        scan = tail;
    }
}

/* Make at least k bytes available at the cursor (fewer only at EOF). Returns available count or -1. */
static ssize_t lr_peek(lreader *r, size_t k)
{
    while (r->len - r->pos < k) {
        ssize_t got = lr_fill(r);
        if (got < 0) return -1;
        if (got == 0) break;
    }
    return (ssize_t)(r->len - r->pos);
}

/* ------------------------------------------------------------------------- */
/* text the way Python's text mode reads it                                   */
/* ------------------------------------------------------------------------- */

/* Index of the first byte of s[0..n) that is a carriage return or not ASCII; n if there is none. */
static size_t find_special(const uint8_t *s, size_t n)
{
    size_t i = 0;
#ifdef MG_SSE2
    const __m128i cr = _mm_set1_epi8('\r');
    for (; i + 16 <= n; i += 16) {
        const __m128i x = _mm_loadu_si128((const __m128i *)(const void *)(s + i));
        const unsigned m = (unsigned)_mm_movemask_epi8(_mm_or_si128(x, _mm_cmpeq_epi8(x, cr)));
        if (m) return i + (size_t)__builtin_ctz(m);
    }
#else
    for (; i + 8 <= n; i += 8) {
        uint64_t w;
        memcpy(&w, s + i, 8);
        const uint64_t y = w ^ 0x0D0D0D0D0D0D0D0Dull; /* a zero byte wherever s has a carriage return */
        if ((w | ((y - 0x0101010101010101ull) & ~y)) & 0x8080808080808080ull) break;
    }
#endif
    for (; i < n; i++)
        if (s[i] == '\r' || s[i] >= 0x80) return i;
    return n;
}

/*
 * Strict UTF-8, one byte at a time, as Python's decoder accepts it: shortest forms only, no
 * surrogates, nothing above U+10FFFF. `need` is the number of bytes still missing from the
 * current character; the next one must lie in [lo, hi]. Returns -1 at a byte Python rejects.
 */
typedef struct { uint8_t need, lo, hi; } utf8_state;

static inline int utf8_step(utf8_state *u, uint8_t b)
{
    if (u->need) {
        if (b < u->lo || b > u->hi) return -1;
        u->need--; u->lo = 0x80; u->hi = 0xBF;
        return 0;
    }
    if (b < 0x80) return 0;
    u->lo = 0x80; u->hi = 0xBF;
    if (b >= 0xC2 && b <= 0xDF) u->need = 1;
    else if (b == 0xE0) { u->need = 2; u->lo = 0xA0; }
    else if (b == 0xED) { u->need = 2; u->hi = 0x9F; }
    else if (b >= 0xE1 && b <= 0xEF) u->need = 2;
    else if (b == 0xF0) { u->need = 3; u->lo = 0x90; }
    else if (b >= 0xF1 && b <= 0xF3) u->need = 3;
    else if (b == 0xF4) { u->need = 3; u->hi = 0x8F; }
    else return -1;
    return 0;
}

/*
 * 1 if s[0..n) is a complete piece of text that Python decodes without an error: valid UTF-8
 * when Python reads files as UTF-8 (text_utf8), otherwise ASCII, the only thing known to be safe.
 */
static int text_ok(int text_utf8, const uint8_t *s, size_t n)
{
    utf8_state u = {0, 0, 0};
    size_t i = 0;
    while (i < n) {
        if (!u.need) {
            i += find_special(s + i, n - i);
            if (i == n) break;
            if (s[i] < 0x80) { i++; continue; } /* a carriage return */
            if (!text_utf8) return 0;
        }
        if (utf8_step(&u, s[i]) < 0) return 0;
        i++;
    }
    return u.need == 0;
}

/* text_ok() as it is: used for the replacement table and by the tests that compare it with bytes.decode(). */
int mg_text_ok(int text_utf8, const uint8_t *s, uint64_t n) { return text_ok(text_utf8, s, (size_t)n); }

/*
 * Consume through the next '\n' without keeping the line. Returns 1, 0 at EOF, -1 on error.
 * With as_text the line is also checked to be text that Python's text mode reads the same way:
 * a carriage return must be part of "\r\n" (a bare one would be a line break, which the kernel
 * does not emulate) and the bytes must decode, see text_ok(). The line can be far longer than
 * the buffer, so the state of both checks is carried from one piece to the next.
 */
static int lr_skip_line(lreader *r, int as_text)
{
    mg_ctx *c = r->c;
    int cr_pending = 0;
    utf8_state u = {0, 0, 0};
    for (;;) {
        uint8_t *s = r->buf + r->pos;
        size_t avail = r->len - r->pos;
        uint8_t *nl = memchr(s, '\n', avail);
        size_t span = nl ? (size_t)(nl - s) + 1 : avail;
        if (as_text && span) {
            if (cr_pending && s[0] != '\n')
                return mg_fail(c, MG_EUNSUPPORTED, "bare carriage return in input"), -1;
            cr_pending = 0;
            size_t i = 0;
            while (i < span) {
                if (!u.need) {
                    i += find_special(s + i, span - i);
                    if (i == span) break;
                    if (s[i] == '\r') {
                        if (i + 1 == span) { cr_pending = 1; break; }
                        if (s[i + 1] != '\n')
                            return mg_fail(c, MG_EUNSUPPORTED, "bare carriage return in input"), -1;
                        i += 2;
                        continue;
                    }
                    if (!c->text_utf8)
                        return mg_fail(c, MG_EUNSUPPORTED, "non-ASCII text in a file that is not read as UTF-8"), -1;
                }
                if (utf8_step(&u, s[i]) < 0)
                    return mg_fail(c, MG_EUNSUPPORTED, "text that is not valid UTF-8 in input"), -1;
                i++;
            }
        }
        if (nl) { r->pos += span; return 1; }
        r->pos = r->len;
        ssize_t got = lr_fill(r);
        if (got < 0) return -1;
        if (got == 0) {
            if (as_text && u.need)
                return mg_fail(c, MG_EUNSUPPORTED, "text that is not valid UTF-8 in input"), -1;
            return 0;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* GFA loading                                                                */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint32_t id;
    uint32_t len;
    uint8_t *ptr;
} segrec;

/* Sequences must be ASCII without NUL bytes (NUL marks "outside the path" in the kernel). */
static int sequence_bytes_ok(const uint8_t *s, size_t n)
{
    size_t i = 0;
#ifdef MG_SSE2
    const __m128i zero = _mm_setzero_si128();
    for (; i + 16 <= n; i += 16) {
        __m128i x = _mm_loadu_si128((const __m128i *)(const void *)(s + i));
        if (_mm_movemask_epi8(_mm_or_si128(x, _mm_cmpeq_epi8(x, zero)))) return 0;
    }
#endif
    for (; i < n; i++)
        if (s[i] >= 0x80 || s[i] == 0) return 0;
    return 1;
}

struct gfa_chunk_res {
    segrec *rec;
    size_t n, cap;
};

typedef struct {
    mg_ctx *c;
    lreader lr;
    uint8_t **arena;
    size_t narena, caparena;
    uint8_t *cur;
    size_t cur_len, cur_cap;
} gfa_thread;

static uint8_t *arena_put(gfa_thread *t, const uint8_t *s, size_t n)
{
    if (!t->cur || t->cur_len + n > t->cur_cap) {
        size_t cap = (size_t)64 << 20;
        if (cap < n) cap = n;
        uint8_t *b = malloc(cap);
        if (!b) { mg_oom(t->c, cap); return NULL; }
        if (grow(t->c, &t->arena, &t->caparena, t->narena + 1, sizeof(uint8_t *)) < 0) { free(b); return NULL; }
        t->arena[t->narena++] = b;
        t->cur = b; t->cur_len = 0; t->cur_cap = cap;
    }
    uint8_t *dst = t->cur + t->cur_len;
    memcpy(dst, s, n);
    t->cur_len += n;
    return dst;
}

static int gfa_chunk(gfa_thread *t, uint64_t k)
{
    mg_ctx *c = t->c;
    lreader *r = &t->lr;
    struct gfa_chunk_res *res = &c->gfa_res[k];
    uint64_t a = k * c->gfa_chunk, b = a + c->gfa_chunk;
    if (b > c->gfa_size) b = c->gfa_size;
    r->ra_limit = b + ((uint64_t)256 << 10);

    if (a == 0) {
        lr_seek(r, 0);
    } else {
        lr_seek(r, a - 1);
        int rc = lr_skip_line(r, 0);
        if (rc < 0) return -1;
        if (rc == 0) return 0;
    }
    for (;;) {
        uint64_t ls = r->base + r->pos;
        if (ls >= b) break;
        ssize_t av = lr_peek(r, 2);
        if (av < 0) return -1;
        if (av == 0) break;
        if (!(av >= 2 && r->buf[r->pos] == 'S' && r->buf[r->pos + 1] == '\t')) {
            int rc = lr_skip_line(r, 1);
            if (rc < 0) return -1;
            if (rc == 0) break;
            continue;
        }
        uint8_t *line; size_t n; uint64_t off;
        int rc = lr_line(r, &line, &n, &off);
        if (rc < 0) return -1;
        if (rc == 0) break;
        while (n && line[n - 1] == '\r') n--; /* line.rstrip("\r\n") */
        /* fields = line.split("\t", 3); name = fields[1]; sequence = fields[2] */
        uint8_t *name = line + 2, *end = line + n;
        uint8_t *t1 = memchr(name, '\t', (size_t)(end - name));
        if (!t1)
            return mg_fail(c, MG_EUNSUPPORTED, "GFA S line without a sequence field at byte %llu", (unsigned long long)off);
        uint8_t *sq = t1 + 1;
        uint8_t *t2 = memchr(sq, '\t', (size_t)(end - sq));
        size_t nlen = (size_t)(t1 - name), slen = (size_t)((t2 ? t2 : end) - sq);
        if (memchr(line, '\r', n))
            return mg_fail(c, MG_EUNSUPPORTED, "bare carriage return in GFA S line at byte %llu", (unsigned long long)off);
        /* Python decodes the whole line before it splits it, so what follows the sequence must be
           text as well (name and sequence are held to stricter rules below) */
        if (t2 && !text_ok(c->text_utf8, t2, (size_t)(end - t2)))
            return mg_fail(c, MG_EUNSUPPORTED, "GFA S line at byte %llu has text Python may not decode", (unsigned long long)off);
        /* segment names must be canonical decimal integers */
        if (nlen == 0 || nlen > 10 || (nlen > 1 && name[0] == '0'))
            return mg_fail(c, MG_EUNSUPPORTED, "segment name '%.*s' is not a plain integer", (int)(nlen > 40 ? 40 : nlen), name);
        uint64_t id = 0;
        for (size_t i = 0; i < nlen; i++) {
            if (name[i] < '0' || name[i] > '9')
                return mg_fail(c, MG_EUNSUPPORTED, "segment name '%.*s' is not a plain integer", (int)(nlen > 40 ? 40 : nlen), name);
            id = id * 10 + (uint64_t)(name[i] - '0');
        }
        if (id >= INVALID_ID - 1)
            return mg_fail(c, MG_EUNSUPPORTED, "segment id %llu is too large", (unsigned long long)id);
        if (slen >= 0xFFFFFFFFull)
            return mg_fail(c, MG_EUNSUPPORTED, "segment %llu is too long", (unsigned long long)id);
        if (!sequence_bytes_ok(sq, slen))
            return mg_fail(c, MG_EUNSUPPORTED, "unsupported byte in the sequence of segment %llu", (unsigned long long)id);
        if (grow(c, &res->rec, &res->cap, res->n + 1, sizeof(segrec)) < 0) return -1;
        uint8_t *p = arena_put(t, sq, slen);
        if (!p) return -1;
        res->rec[res->n].id = (uint32_t)id;
        res->rec[res->n].len = (uint32_t)slen;
        res->rec[res->n].ptr = p;
        res->n++;
    }
    return 0;
}

static void *gfa_scan_worker(void *arg)
{
    gfa_thread *t = arg;
    mg_ctx *c = t->c;
    int fd = open_input(c, c->gfa_path);
    if (fd < 0) return NULL;
    if (lr_init(&t->lr, c, fd, c->gfa_size, (size_t)8 << 20) == 0) {
        for (;;) {
            if (atomic_load(&c->err)) break;
            uint64_t k = atomic_fetch_add(&c->next_item, 1);
            if (k >= c->gfa_nchunks) break;
            if (gfa_chunk(t, k) < 0) { no_silent_stop(c); break; }
        }
    }
    lr_close(&t->lr);
    close(fd);
    return NULL;
}

typedef struct {
    mg_ctx *c;
    const uint32_t *rec_idx;
    const uint64_t *chunk_first;
} gfa_copy_arg;

static void *gfa_copy_worker(void *arg)
{
    gfa_copy_arg *a = arg;
    mg_ctx *c = a->c;
    for (;;) {
        uint64_t k = atomic_fetch_add(&c->next_item, 1);
        if (k >= c->gfa_nchunks) break;
        struct gfa_chunk_res *res = &c->gfa_res[k];
        for (size_t i = 0; i < res->n; i++) {
            segrec *s = &res->rec[i];
            if (a->rec_idx[s->id] == (uint32_t)(a->chunk_first[k] + i))
                memcpy(c->seq + c->seg_off[s->id], s->ptr, s->len);
        }
    }
    return NULL;
}

int mg_load_gfa(mg_ctx *c, const char *path)
{
    double t0 = now_sec(), c0 = cpu_sec(), s0 = sys_sec();
    int rc = -1;
    gfa_thread *th = NULL;
    uint32_t *rec_idx = NULL;
    uint64_t *chunk_first = NULL;

    if (input_size(c, path, &c->gfa_size) < 0) return atomic_load(&c->err);
    c->gfa_path = path;
    c->gfa_chunk = (uint64_t)32 << 20;
    c->gfa_nchunks = (c->gfa_size + c->gfa_chunk - 1) / c->gfa_chunk;
    c->gfa_res = calloc(c->gfa_nchunks ? c->gfa_nchunks : 1, sizeof *c->gfa_res);
    th = calloc((size_t)c->nthreads, sizeof *th);
    if (!c->gfa_res || !th) { mg_oom(c, 0); goto done; }
    for (int i = 0; i < c->nthreads; i++) th[i].c = c;
    atomic_store(&c->next_item, 0);
    if (run_threads(c, gfa_scan_worker, th, sizeof *th) < 0) goto done;
    if (check_input_end(c, path, c->gfa_size) < 0) goto done;

    /* The last S record of a name wins, as in dict(...). */
    uint64_t nrec = 0, max_id = 0;
    chunk_first = malloc(sizeof(uint64_t) * (c->gfa_nchunks + 1));
    if (!chunk_first) { mg_oom(c, 0); goto done; }
    for (uint64_t k = 0; k < c->gfa_nchunks; k++) {
        chunk_first[k] = nrec;
        nrec += c->gfa_res[k].n;
        for (size_t i = 0; i < c->gfa_res[k].n; i++)
            if (c->gfa_res[k].rec[i].id > max_id) max_id = c->gfa_res[k].rec[i].id;
    }
    if (nrec == 0) { mg_fail(c, MG_EUNSUPPORTED, "no S lines found in %s", path); goto done; }
    if (nrec >= INVALID_ID) { mg_fail(c, MG_EUNSUPPORTED, "too many segments"); goto done; }
    if (max_id > 16 * nrec + 1000000) {
        mg_fail(c, MG_EUNSUPPORTED, "segment ids are too sparse (max id %llu for %llu segments)",
                (unsigned long long)max_id, (unsigned long long)nrec);
        goto done;
    }
    c->max_id = (uint32_t)max_id;
    rec_idx = malloc(sizeof(uint32_t) * (max_id + 1));
    c->seg_off = big_alloc(sizeof(uint64_t) * (max_id + 2));
    c->eff = big_alloc(sizeof(uint32_t) * (max_id + 1));
    if (!rec_idx || !c->seg_off || !c->eff) { mg_oom(c, 0); goto done; }
    memset(rec_idx, 0xFF, sizeof(uint32_t) * (max_id + 1));
    for (uint64_t k = 0; k < c->gfa_nchunks; k++)
        for (size_t i = 0; i < c->gfa_res[k].n; i++)
            rec_idx[c->gfa_res[k].rec[i].id] = (uint32_t)(chunk_first[k] + i);
    uint64_t total = 0, nseg = 0, k = 0;
    size_t i = 0;
    /* Walk the records in file order once more to pick up the lengths of the winners. */
    for (uint64_t id = 0; id <= max_id; id++) c->seg_off[id] = 0;
    for (k = 0; k < c->gfa_nchunks; k++)
        for (i = 0; i < c->gfa_res[k].n; i++) {
            segrec *s = &c->gfa_res[k].rec[i];
            if (rec_idx[s->id] == (uint32_t)(chunk_first[k] + i)) c->seg_off[s->id] = s->len;
        }
    for (uint64_t id = 0; id <= max_id; id++) {
        uint64_t len = c->seg_off[id];
        c->seg_off[id] = total;
        total += len;
        if (rec_idx[id] != INVALID_ID) { c->eff[id] = (uint32_t)id; nseg++; }
        else c->eff[id] = INVALID_ID;
    }
    c->seg_off[max_id + 1] = total;
    c->total_len = total;
    c->nseg = nseg;
    c->seq = big_alloc(total + 16);
    if (!c->seq) { mg_oom(c, total); goto done; }
    memset(c->seq + total, 0, 16);
    gfa_copy_arg *ca = malloc(sizeof *ca * (size_t)c->nthreads);
    if (!ca) { mg_oom(c, 0); goto done; }
    for (int j = 0; j < c->nthreads; j++) { ca[j].c = c; ca[j].rec_idx = rec_idx; ca[j].chunk_first = chunk_first; }
    atomic_store(&c->next_item, 0);
    int cr = run_threads(c, gfa_copy_worker, ca, sizeof *ca);
    free(ca);
    if (cr < 0) goto done;

    c->shift = 22;
    while ((total >> c->shift) >= 1024 && c->shift < 24) c->shift++;
    if (c->tune_shift) c->shift = c->tune_shift;
    if ((total >> c->shift) >= 16384) { mg_fail(c, MG_EUNSUPPORTED, "graph is too large (%llu bases)", (unsigned long long)total); goto done; }
    c->nbuckets = (uint32_t)(total >> c->shift) + 1;
    rc = 0;

done:
    if (th) {
        for (int j = 0; j < c->nthreads; j++) {
            for (size_t a = 0; a < th[j].narena; a++) free(th[j].arena[a]);
            free(th[j].arena);
            free(th[j].lr.buf);
        }
        free(th);
    }
    if (c->gfa_res) {
        for (uint64_t q = 0; q < c->gfa_nchunks; q++) free(c->gfa_res[q].rec);
        free(c->gfa_res);
        c->gfa_res = NULL;
    }
    free(rec_idx);
    free(chunk_first);
    c->gfa_path = NULL;
    c->t_gfa = now_sec() - t0;
    c->cpu_gfa = cpu_sec() - c0;
    c->sys_gfa = sys_sec() - s0;
    (void)rc;
    return atomic_load(&c->err);
}

/* Node replacement: a path node `from` is treated as node `to` (INVALID_ID: unknown target). */
int mg_set_replacements(mg_ctx *c, const uint32_t *from, const uint32_t *to, uint64_t n)
{
    if (!c->eff) { mg_fail(c, MG_ESYS, "graph not loaded"); return atomic_load(&c->err); }
    /* Evaluate every target against the unmodified table first: replacement is not transitive. */
    uint32_t *val = malloc(sizeof(uint32_t) * (n ? n : 1));
    if (!val) { mg_oom(c, n * 4); return atomic_load(&c->err); }
    for (uint64_t i = 0; i < n; i++) {
        uint32_t t = to[i];
        val[i] = (t != INVALID_ID && t <= c->max_id && c->eff[t] == t) ? t : INVALID_ID;
    }
    /* Later pairs override earlier ones, like dict.update(). */
    for (uint64_t i = 0; i < n; i++)
        if (from[i] <= c->max_id) c->eff[from[i]] = val[i];
    free(val);
    return 0;
}

/* A JSON string that is a plain segment id: "123". Returns 0 and advances, or -1. */
static int json_id(const uint8_t **pp, const uint8_t *e, uint32_t *out)
{
    const uint8_t *p = *pp;
    if (p == e || *p++ != '"') return -1;
    const uint8_t *d = p;
    uint64_t v = 0;
    while (p < e && *p >= '0' && *p <= '9' && p - d <= 10) { v = v * 10 + (uint64_t)(*p - '0'); p++; }
    if (p == d || p - d > 10 || (p - d > 1 && d[0] == '0') || p == e || *p != '"' || v >= INVALID_ID - 1) return -1;
    *out = (uint32_t)v;
    *pp = p + 1;
    return 0;
}

/*
 * Read the node replacement table written by PrepareGenome, {"CT": {"12": "13", ...}, "GA": {...}},
 * and apply it. Returns 0 when done and 1 when the file is anything but that plain shape; the
 * caller then reads it with a complete JSON parser (replacement.c).
 */
int mg_load_replacements(mg_ctx *c, const char *path)
{
    int rc = 1;
    uint8_t *buf = NULL;
    uint32_t *from = NULL, *to = NULL;
    size_t np = 0, cap = 0;
    const uint8_t *names[64];
    size_t name_len[64], ngroups = 0;
    /* Looked at before it is opened: a pipe is not touched. */
    struct stat st;
    if (stat(path, &st) < 0 || !S_ISREG(st.st_mode) || st.st_size <= 0 || (uint64_t)st.st_size > ((uint64_t)1 << 36)) return 1;
    int fd = open(path, O_RDONLY);
    if (fd < 0) return 1;
    size_t n = (size_t)st.st_size;
    buf = malloc(n);
    if (!buf || pread_full(c, fd, buf, n, 0) < 0) { close(fd); free(buf); return atomic_load(&c->err) ? atomic_load(&c->err) : 1; }
    {
        /* more data than the reported size (see check_input_end): Python reads it all */
        uint8_t byte;
        const ssize_t more = pread(fd, &byte, 1, (off_t)n);
        close(fd);
        if (more != 0) { free(buf); return 1; }
    }

    const uint8_t *p = buf, *e = buf + n;
#define WS() while (p < e && (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r')) p++
    WS();
    if (p == e || *p++ != '{') goto done;
    WS();
    if (p < e && *p == '}') {
        p++;
    } else for (;;) {
        WS();
        if (p == e || *p++ != '"') goto done;
        const uint8_t *nm = p;
        while (p < e && *p != '"') { if (*p == '\\' || *p < 0x20 || *p >= 0x7f) goto done; p++; }
        if (p == e) goto done;
        /* a repeated group name would replace the earlier group in Python */
        for (size_t i = 0; i < ngroups; i++)
            if (name_len[i] == (size_t)(p - nm) && memcmp(names[i], nm, name_len[i]) == 0) goto done;
        if (ngroups == 64) goto done;
        names[ngroups] = nm; name_len[ngroups] = (size_t)(p - nm); ngroups++;
        p++;
        WS();
        if (p == e || *p++ != ':') goto done;
        WS();
        if (p == e || *p++ != '{') goto done;
        WS();
        if (p < e && *p == '}') {
            p++;
        } else for (;;) {
            uint32_t k, v;
            WS();
            if (json_id(&p, e, &k) < 0) goto done;
            WS();
            if (p == e || *p++ != ':') goto done;
            WS();
            if (json_id(&p, e, &v) < 0) goto done;
            if (np == cap) {
                size_t ncap = cap ? cap * 2 : ((size_t)1 << 20);
                uint32_t *a = realloc(from, ncap * sizeof(uint32_t));
                if (a) from = a;
                uint32_t *b2 = realloc(to, ncap * sizeof(uint32_t));
                if (b2) to = b2;
                if (!a || !b2) goto done;
                cap = ncap;
            }
            from[np] = k; to[np] = v; np++;
            WS();
            if (p == e) goto done;
            if (*p == ',') { p++; continue; }
            if (*p == '}') { p++; break; }
            goto done;
        }
        WS();
        if (p == e) goto done;
        if (*p == ',') { p++; continue; }
        if (*p == '}') { p++; break; }
        goto done;
    }
    WS();
#undef WS
    if (p != e) goto done;
    rc = mg_set_replacements(c, from, to, np);

done:
    free(buf); free(from); free(to);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* map: alignments -> call records                                            */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint8_t *p;
    uint32_t len, cap;
    uint32_t last;
    uint8_t qt[3], nq; /* genotype records: the first three qualities seen in the block get short codes */
} bbuf;

typedef struct { uint32_t start, len; } cstok;
typedef struct { uint64_t pos; uint64_t len; uint8_t type; } indel_t;

typedef struct {
    mg_ctx *c;
    int tid;
    lreader lr;

    uint8_t *gname; size_t gname_len, gname_cap;
    uint8_t *pname; size_t pname_len, pname_cap;

    uint64_t *mev; size_t nm, capm;
    uint64_t *gev; size_t ng, capg;

    uint32_t *pid; int8_t *por; uint64_t *pcum; uint64_t *pk; size_t npath, cappath;
    uint8_t *win; size_t capwin;
    uint32_t *ib; size_t capib;       /* indices of the aligned bases worth a look */
    uint64_t *stmp; size_t capstmp;   /* merge buffer of sort_dedup */
    uint8_t *bs, *ph; size_t capbs, capph;
    cstok *tok; size_t captok;
    indel_t *ind; size_t capind;

    bbuf *bb[2];
    uint32_t *touched[2]; size_t ntouched[2], captouched[2];

    uint8_t *wbuf; size_t wcap;
    uint64_t foff;
    blockref *idx[2]; size_t nidx[2], capidx[2];
    uint64_t bytes[2], events[2];

    uint64_t n_aligned, n_multi, n_lowconf, n_skipped, n_groups;
    uint64_t cur_off; /* file offset of the line being parsed, for messages */
} map_thread;

/*
 * An alignment record the kernel does not reproduce exactly. Normally this ends the run (-1);
 * in survey mode the record is listed and skipped (-2).
 */
static int bail_record(map_thread *t, const char *fmt, ...)
{
    mg_ctx *c = t->c;
    char msg[600];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    if (c->survey) {
        if (atomic_fetch_add(&c->n_unsupported, 1) < 50) fprintf(stderr, "[" MG_PROGRAM_NAME "] unsupported record: %s\n", msg);
        return -2;
    }
    mg_fail(c, MG_EUNSUPPORTED, "%s", msg);
    return -1;
}

#define BAIL(t, ...) bail_record(t, __VA_ARGS__)

static inline int parse_uint(const uint8_t *s, size_t n, uint64_t *out)
{
    if (n == 0 || n > 18) return -1;
    uint64_t v = 0;
    for (size_t i = 0; i < n; i++) {
        unsigned d = (unsigned)s[i] - '0';
        if (d > 9) return -1;
        v = v * 10 + d;
    }
    *out = v;
    return 0;
}

/* int() of an optionally signed plain decimal. */
static inline int parse_int(const uint8_t *s, size_t n, int64_t *out)
{
    int neg = 0;
    if (n && (s[0] == '-' || s[0] == '+')) { neg = s[0] == '-'; s++; n--; }
    uint64_t v;
    if (parse_uint(s, n, &v) < 0) return -1;
    *out = neg ? -(int64_t)v : (int64_t)v;
    return 0;
}

static int cmp_u64(const void *x, const void *y)
{
    uint64_t a = *(const uint64_t *)x, b = *(const uint64_t *)y;
    return (a > b) - (a < b);
}

/*
 * Sort and drop duplicates: the calls of one read pair form a set. The calls of an alignment
 * come out in path order, so the input is a handful of monotone runs: reverse the falling
 * ones and merge.
 */
static size_t sort_dedup(mg_ctx *c, uint64_t *a, size_t n, uint64_t **tmpp, size_t *tmpcap)
{
    enum { MAXRUNS = 32 };
    if (n < 2) return n;
    size_t rs[MAXRUNS + 1];
    int nr = 0;
    size_t i = 0;
    while (i < n) {
        size_t j = i + 1;
        if (j < n && a[j] < a[i]) {
            while (j < n && a[j] < a[j - 1]) j++;
            for (size_t x = i, y = j - 1; x < y; x++, y--) { uint64_t v = a[x]; a[x] = a[y]; a[y] = v; }
        } else {
            while (j < n && a[j] >= a[j - 1]) j++;
        }
        if (nr == MAXRUNS) { nr = -1; break; }
        rs[nr++] = i;
        i = j;
    }
    if (nr < 0) {
        qsort(a, n, sizeof(uint64_t), cmp_u64);
    } else if (nr > 1) {
        if (grow(c, tmpp, tmpcap, n, sizeof(uint64_t)) < 0) return (size_t)-1;
        uint64_t *tmp = *tmpp;
        rs[nr] = n;
        while (nr > 1) {
            int w = 0;
            for (int k = 0; k < nr; k += 2) {
                size_t lo = rs[k];
                if (k + 1 < nr) {
                    size_t mid = rs[k + 1], hi = rs[k + 2];
                    size_t ln = mid - lo, x = 0, y = mid, o = lo;
                    memcpy(tmp, a + lo, ln * sizeof(uint64_t));
                    while (x < ln && y < hi) a[o++] = (a[y] < tmp[x]) ? a[y++] : tmp[x++];
                    while (x < ln) a[o++] = tmp[x++];
                }
                rs[w++] = lo;
            }
            rs[w] = n;
            nr = w;
        }
    }
    size_t w = 1;
    for (i = 1; i < n; i++)
        if (a[i] != a[w - 1]) a[w++] = a[i];
    return w;
}

static inline bbuf *bucket_buf(map_thread *t, int stream, uint32_t bucket, uint32_t need)
{
    bbuf *b = &t->bb[stream][bucket];
    if (b->len == 0) {
        if (grow(t->c, &t->touched[stream], &t->captouched[stream], t->ntouched[stream] + 1, sizeof(uint32_t)) < 0) return NULL;
        t->touched[stream][t->ntouched[stream]++] = bucket;
        b->last = 0;
        b->nq = 0;
    }
    if (b->len + need > b->cap) {
        /* a block stays below 2 GiB, so its length and the doubling below fit in 32 bits */
        if ((uint64_t)b->len + need > 0x7FFFFFFFu) {
            mg_fail(t->c, MG_EUNSUPPORTED, "too many calls in one stretch of the graph from one piece of the alignment file");
            return NULL;
        }
        uint64_t ncap = b->cap ? (uint64_t)b->cap * 2 : 1024;
        while (ncap < (uint64_t)b->len + need) ncap *= 2;
        uint8_t *np = realloc(b->p, (size_t)ncap);
        if (!np) { mg_oom(t->c, (size_t)ncap); return NULL; }
        b->p = np; b->cap = (uint32_t)ncap;
    }
    return b;
}

/*
 * Record formats (positions are relative to the bucket start, at most 24 bits):
 *   methylation: [delta:5 | context:2 | methylated:1]; delta 31 = 3-byte absolute position follows
 *   genotype:    [delta:6 | code:2]; delta 63 = 3-byte absolute position follows.
 *                code 0-2: the read shows the segment base with the code-th quality of the block;
 *                code 3: a byte [differs:1 | quality:7] follows, then the base if it differs. The
 *                first three distinct qualities that appear this way get the codes 0, 1 and 2.
 */
static int flush_group(map_thread *t)
{
    mg_ctx *c = t->c;
    const uint32_t mask = ((uint32_t)1 << c->shift) - 1;
    t->n_groups++;
    if (t->nm) {
        size_t n = sort_dedup(c, t->mev, t->nm, &t->stmp, &t->capstmp);
        if (n == (size_t)-1) return -1;
        for (size_t i = 0; i < n; i++) {
            uint64_t k = t->mev[i], g = k >> 3;
            uint32_t pos = (uint32_t)g & mask, pay = (uint32_t)k & 7;
            bbuf *b = bucket_buf(t, STREAM_M, (uint32_t)(g >> c->shift), 4);
            if (!b) return -1;
            if (pos >= b->last && pos - b->last < 31) {
                b->p[b->len++] = (uint8_t)(((pos - b->last) << 3) | pay);
            } else {
                b->p[b->len++] = (uint8_t)((31u << 3) | pay);
                b->p[b->len++] = (uint8_t)pos; b->p[b->len++] = (uint8_t)(pos >> 8); b->p[b->len++] = (uint8_t)(pos >> 16);
            }
            b->last = pos;
        }
        t->events[STREAM_M] += n;
        t->nm = 0;
    }
    if (t->ng) {
        size_t n = sort_dedup(c, t->gev, t->ng, &t->stmp, &t->capstmp);
        if (n == (size_t)-1) return -1;
        for (size_t i = 0; i < n; i++) {
            uint64_t k = t->gev[i], g = k >> 14;
            uint32_t pos = (uint32_t)g & mask;
            uint8_t alt = (uint8_t)((k >> 7) & 127), qual = (uint8_t)(k & 127);
            bbuf *b = bucket_buf(t, STREAM_G, (uint32_t)(g >> c->shift), 6);
            if (!b) return -1;
            const int same = alt == c->seq[g];
            unsigned code = 3;
            if (same) {
                for (unsigned q = 0; q < b->nq; q++) if (b->qt[q] == qual) { code = q; break; }
            }
            if (pos >= b->last && pos - b->last < 63) {
                b->p[b->len++] = (uint8_t)(((pos - b->last) << 2) | code);
            } else {
                b->p[b->len++] = (uint8_t)((63u << 2) | code);
                b->p[b->len++] = (uint8_t)pos; b->p[b->len++] = (uint8_t)(pos >> 8); b->p[b->len++] = (uint8_t)(pos >> 16);
            }
            if (code == 3) {
                if (same) {
                    b->p[b->len++] = qual;
                } else {
                    b->p[b->len++] = (uint8_t)(qual | 0x80);
                    b->p[b->len++] = alt;
                }
                if (b->nq < 3 && !(b->nq > 0 && b->qt[0] == qual) && !(b->nq > 1 && b->qt[1] == qual)) b->qt[b->nq++] = qual;
            }
            b->last = pos;
        }
        t->events[STREAM_G] += n;
        t->ng = 0;
    }
    return 0;
}

static int cmp_u32(const void *x, const void *y)
{
    uint32_t a = *(const uint32_t *)x, b = *(const uint32_t *)y;
    return (a > b) - (a < b);
}

/* Append the records of the finished chunk to the spill file, one block per (stream, bucket). */
static int flush_chunk(map_thread *t, uint64_t chunk)
{
    mg_ctx *c = t->c;
    size_t total = 0;
    for (int s = 0; s < 2; s++)
        for (size_t i = 0; i < t->ntouched[s]; i++) total += t->bb[s][t->touched[s][i]].len;
    if (total == 0) return 0;
    /* a place in a temporary file is kept in 44 bits, see plan_pass() */
    if (t->foff + total > (((uint64_t)1 << 44) - 1))
        return mg_fail(c, MG_EUNSUPPORTED, "too much temporary data for one thread");
    if (total > t->wcap) {
        uint8_t *nb = realloc(t->wbuf, total);
        if (!nb) return mg_oom(c, total);
        t->wbuf = nb; t->wcap = total;
    }
    size_t o = 0;
    for (int s = 0; s < 2; s++) {
        if (t->ntouched[s] > 1) qsort(t->touched[s], t->ntouched[s], sizeof(uint32_t), cmp_u32);
        if (grow(c, &t->idx[s], &t->capidx[s], t->nidx[s] + t->ntouched[s], sizeof(blockref)) < 0) return -1;
        for (size_t i = 0; i < t->ntouched[s]; i++) {
            uint32_t bk = t->touched[s][i];
            bbuf *b = &t->bb[s][bk];
            memcpy(t->wbuf + o, b->p, b->len);
            blockref *br = &t->idx[s][t->nidx[s]++];
            br->chunk = (uint32_t)chunk; br->tid = (uint32_t)t->tid; br->off = t->foff + o; br->len = b->len; br->bucket = bk;
            o += b->len;
            t->bytes[s] += b->len;
            b->len = 0; b->last = 0;
        }
        t->ntouched[s] = 0;
    }
    if (pwrite_full(c, c->spill_fd[t->tid], t->wbuf, total, t->foff) < 0) return -1;
    t->foff += total;
    return 0;
}

/*
 * The body of alignment_to_methylation() for one alignment that passed the filters.
 * Path nodes are in t->pid/por/pcum. Returns 0 (also when the alignment is skipped), -1 on bail.
 */
static int process_alignment(map_thread *t, uint64_t qs0, int64_t qe0, uint64_t path_start,
                             const uint8_t *cs, size_t ncs, const uint8_t *os, size_t nos,
                             const uint8_t *bq, size_t nbq, int has_bq, uint8_t rct)
{
    mg_ctx *c = t->c;

    /* ---- cs_tag_parse ---- */
    size_t ntok = 0;
    {
        size_t start = 0;
        for (size_t i = 0; i < ncs; i++) {
            uint8_t ch = cs[i];
            if ((ch == '+' || ch == '-' || ch == ':' || ch == '*') && i > 0) {
                if (grow(c, &t->tok, &t->captok, ntok + 2, sizeof(cstok)) < 0) return -1;
                t->tok[ntok].start = (uint32_t)start; t->tok[ntok].len = (uint32_t)(i - start); ntok++;
                start = i;
            }
        }
        if (grow(c, &t->tok, &t->captok, ntok + 2, sizeof(cstok)) < 0) return -1;
        t->tok[ntok].start = (uint32_t)start; t->tok[ntok].len = (uint32_t)(ncs - start); ntok++;
    }
    size_t first = 0, last = ntok;
    uint64_t qso = 0, qeo = 0, rl = 0;
    size_t nind = 0;
    if (t->tok[0].len && cs[t->tok[0].start] == '+') { qso = t->tok[0].len - 1; first = 1; }
    if (first >= last) return BAIL(t, "cs tag '%.*s' has no reference span (byte %llu)", (int)(ncs > 60 ? 60 : ncs), cs, (unsigned long long)t->cur_off);
    if (t->tok[last - 1].len && cs[t->tok[last - 1].start] == '-') { qeo = t->tok[last - 1].len - 1; last--; }
    for (size_t j = first; j < last; j++) {
        cstok k = t->tok[j];
        if (k.len == 0) continue;
        uint8_t op = cs[k.start];
        if (op == ':') {
            uint64_t v;
            if (k.len - 1 > 9 || parse_uint(cs + k.start + 1, k.len - 1, &v) < 0)
                return BAIL(t, "unsupported match length in cs tag (byte %llu)", (unsigned long long)t->cur_off);
            rl += v;
        } else if (op == '*') {
            rl += 1;
        } else if (op == '-' || op == '+') {
            if (grow(c, &t->ind, &t->capind, nind + 1, sizeof(indel_t)) < 0) return -1;
            t->ind[nind].pos = rl; t->ind[nind].len = k.len - 1; t->ind[nind].type = op; nind++;
            if (op == '-') rl += k.len - 1;
        }
        if (rl > MAX_ALN_LEN) return BAIL(t, "alignment too long (byte %llu)", (unsigned long long)t->cur_off);
    }

    if (!has_bq) return BAIL(t, "alignment without bq tag (byte %llu)", (unsigned long long)t->cur_off);
    uint64_t qs = qs0 + qso;
    int64_t qe = qe0 - (int64_t)qeo;

    /* original_bs_read[qs:qe], phred_score[qs:qe]; a negative end counts from the end of the string */
    int64_t e1 = qe < 0 ? qe + (int64_t)nos : qe, e2 = qe < 0 ? qe + (int64_t)nbq : qe;
    if (e1 < 0) e1 = 0;
    if (e2 < 0) e2 = 0;
    uint64_t a1 = qs < nos ? qs : nos, b1 = (uint64_t)e1 < nos ? (uint64_t)e1 : nos;
    uint64_t a2 = qs < nbq ? qs : nbq, b2 = (uint64_t)e2 < nbq ? (uint64_t)e2 : nbq;
    size_t len = b1 > a1 ? (size_t)(b1 - a1) : 0, len2 = b2 > a2 ? (size_t)(b2 - a2) : 0;
    if (len != len2) return BAIL(t, "read and quality strings differ in length (byte %llu)", (unsigned long long)t->cur_off);
    const uint8_t *bsp = os + a1, *php = bq + a2;

    /* Rebuild the gapped read exactly as the string operations do. */
    if (nind) {
        if (grow(c, &t->bs, &t->capbs, len + 1, 1) < 0 || grow(c, &t->ph, &t->capph, len + 1, 1) < 0) return -1;
        memcpy(t->bs, bsp, len); memcpy(t->ph, php, len);
        for (size_t j = 0; j < nind; j++) {
            uint64_t s = t->ind[j].pos, l = t->ind[j].len;
            size_t at = s < len ? (size_t)s : len;
            if (t->ind[j].type == '-') {
                if (len + l > MAX_ALN_LEN) return BAIL(t, "alignment too long (byte %llu)", (unsigned long long)t->cur_off);
                if (grow(c, &t->bs, &t->capbs, len + (size_t)l + 1, 1) < 0 || grow(c, &t->ph, &t->capph, len + (size_t)l + 1, 1) < 0) return -1;
                memmove(t->bs + at + l, t->bs + at, len - at); memset(t->bs + at, ' ', (size_t)l);
                memmove(t->ph + at + l, t->ph + at, len - at); memset(t->ph + at, ' ', (size_t)l);
                len += (size_t)l;
            } else {
                size_t e = s + l < len ? (size_t)(s + l) : len;
                memmove(t->bs + at, t->bs + e, len - e);
                memmove(t->ph + at, t->ph + e, len - e);
                len -= e - at;
            }
        }
        bsp = t->bs; php = t->ph;
    }

    uint64_t pl = t->pcum[t->npath];
    uint64_t path_end = path_start + rl;
    uint64_t pa = path_start < pl ? path_start : pl, pb = path_end < pl ? path_end : pl;
    if (pb - pa != rl || len != rl) { t->n_skipped++; return 0; }
    if (rl == 0) return 0;

    if (rct != 'C' && rct != 'G') return 0; /* neither conversion type: nothing can be called */

    /*
     * The stretch of the path that is looked at: the aligned bases plus two bases of context
     * on either side. win[2 + i] is the path base at path_start + i; 0 stands for "outside the path".
     */
    if (grow(c, &t->win, &t->capwin, (size_t)rl + 4, 1) < 0) return -1;
    uint8_t *win = t->win;
    win[0] = win[1] = 0;
    win[rl + 2] = win[rl + 3] = 0;
    {
        uint64_t wstart = path_start >= 2 ? path_start - 2 : 0;
        uint64_t wend = path_end + 2 < pl ? path_end + 2 : pl;
        size_t o = (size_t)(wstart + 2 - path_start);
        for (size_t i = 0; i < t->npath; i++) {
            uint64_t n0 = t->pcum[i], n1 = t->pcum[i + 1];
            if (n1 <= wstart) continue;
            if (n0 >= wend) break;
            uint64_t t0 = (wstart > n0 ? wstart : n0) - n0, t1 = (wend < n1 ? wend : n1) - n0;
            const uint8_t *sq = c->seq + c->seg_off[t->pid[i]];
            if (t->por[i] > 0) {
                memcpy(win + o, sq + t0, (size_t)(t1 - t0));
                o += (size_t)(t1 - t0);
            } else {
                uint64_t L = n1 - n0;
                for (uint64_t q = t0; q < t1; q++) win[o++] = g_comp[sq[L - 1 - q]];
            }
        }
    }

    /* Pass 1: aligned C/G positions with a usable base quality (a gap has no quality). */
    if (grow(c, &t->ib, &t->capib, (size_t)rl + 1, sizeof(uint32_t)) < 0) return -1;
    uint32_t *ib = t->ib;
    size_t nk = 0;
    {
        /* phred_to_int(q) = ord(q) - 33 has to reach the threshold */
        const int64_t q64 = c->phred_min + 33;
        const int qmin = q64 < 0 ? 0 : (q64 > 256 ? 256 : (int)q64);
        const uint8_t *wb = win + 2;
        for (size_t i = 0; i < (size_t)rl; i++) {
            ib[nk] = (uint32_t)i;
            nk += (size_t)(g_iscg[wb[i]] & ((int)php[i] >= qmin) & (bsp[i] != ' '));
        }
    }

    /* Pass 2: a position gives a methylation call on reads of its own conversion type and
       genotype evidence on reads of the other type. */
    const int do_g = c->do_gcall, cg_only = c->cg_only;
    if (grow(c, &t->mev, &t->capm, t->nm + nk, sizeof(uint64_t)) < 0) return -1;
    if (do_g && grow(c, &t->gev, &t->capg, t->ng + nk, sizeof(uint64_t)) < 0) return -1;
    uint64_t *mev = t->mev, *gev = t->gev;
    size_t nm = t->nm, ng = t->ng;
    size_t si = 0;
    for (size_t j = 0; j < nk; j++) {
        const size_t i = ib[j];
        const uint64_t p = path_start + i;
        const uint8_t rb = win[i + 2], read_base = bsp[i];
        while (p >= t->pcum[si + 1]) si++;
        const int fwd = t->por[si] > 0;
        const uint64_t g = fwd ? t->pk[si] + p : t->pk[si] - p;
        if (rb == rct) {
            unsigned cat, meth;
            if (rb == 'C') {
                if (read_base != 'C' && read_base != 'T') continue;
                meth = read_base == 'C';
                cat = CONTEXT[g_ctx_g[win[i + 3]] * 3 + g_ctx_g[win[i + 4]]];
            } else {
                if (read_base != 'G' && read_base != 'A') continue;
                meth = read_base == 'G';
                cat = CONTEXT[g_ctx_c[win[i + 1]] * 3 + g_ctx_c[win[i]]];
            }
            if (cg_only && cat != 0) continue;
            mev[nm++] = (g << 3) | (cat << 1) | meth;
        } else if (do_g) {
            const uint8_t alt = fwd ? read_base : g_altcomp[read_base];
            gev[ng++] = (g << 14) | ((uint64_t)alt << 7) | php[i];
        }
    }
    t->nm = nm; t->ng = ng;
    return 0;
}

/* One GAF record: get_best_alignment_from_same_read_pair() followed by alignment_to_methylation(). */
static int process_line(map_thread *t, const uint8_t *line, size_t n)
{
    mg_ctx *c = t->c;
    uint32_t fs[MAX_FIELDS + 2];
    if (n && line[n - 1] == '\r') n--;
    if (n == 0) return BAIL(t, "empty line in alignment file (byte %llu)", (unsigned long long)t->cur_off);
    if (n > MAX_RECORD_LEN) return BAIL(t, "alignment record of more than 1 GiB (byte %llu)", (unsigned long long)t->cur_off);
    if (g_cls[line[0]] || g_cls[line[n - 1]])
        return BAIL(t, "alignment record starts or ends with whitespace (byte %llu)", (unsigned long long)t->cur_off);

    size_t nf = 0, i = 0;
    fs[0] = 0;
#ifdef MG_SSE2
    {
        /* Tabs split the record; every other byte must be printable ASCII, and a space may
           only appear inside the read name. Anything else is reported by the loop below. */
        const __m128i v_tab = _mm_set1_epi8('\t'), v_sp = _mm_set1_epi8(' ');
        const __m128i v_lo = _mm_set1_epi8(0x1f), v_hi = _mm_set1_epi8(0x7f);
        unsigned bad = 0;
        size_t f = 0, j = 0;
        for (; j + 16 <= n; j += 16) {
            __m128i x = _mm_loadu_si128((const __m128i *)(const void *)(line + j));
            __m128i is_tab = _mm_cmpeq_epi8(x, v_tab);
            __m128i ok = _mm_or_si128(_mm_and_si128(_mm_cmpgt_epi8(x, v_lo), _mm_cmpgt_epi8(v_hi, x)), is_tab);
            unsigned tm = (unsigned)_mm_movemask_epi8(is_tab), sm = (unsigned)_mm_movemask_epi8(_mm_cmpeq_epi8(x, v_sp));
            bad |= (unsigned)_mm_movemask_epi8(ok) ^ 0xFFFFu;
            if (sm) {
                if (f > 0) bad |= 1;
                else if (tm && (sm >> __builtin_ctz(tm))) bad |= 1;
            }
            while (tm) {
                unsigned b = (unsigned)__builtin_ctz(tm);
                tm &= tm - 1;
                if (f + 1 >= MAX_FIELDS) { bad |= 1; break; }
                fs[++f] = (uint32_t)(j + b) + 1;
            }
        }
        if (!bad) { nf = f; i = j; }
    }
#endif
    for (; i < n; i++) {
        uint8_t cl = g_cls[line[i]];
        if (cl) {
            if (cl == 1) {
                if (nf + 1 >= MAX_FIELDS) return BAIL(t, "too many fields (byte %llu)", (unsigned long long)t->cur_off);
                fs[++nf] = (uint32_t)i + 1;
            } else if (cl == 2) {
                if (nf != 0) return BAIL(t, "space inside an alignment field (byte %llu)", (unsigned long long)t->cur_off);
            } else {
                return BAIL(t, "unsupported character 0x%02x in alignment file (byte %llu)", line[i], (unsigned long long)t->cur_off);
            }
        }
    }
    nf++;
    fs[nf] = (uint32_t)n + 1;
#define F(i) (line + fs[i])
#define FL(i) ((size_t)(fs[(i) + 1] - fs[i] - 1))
    if (nf < 13) return BAIL(t, "alignment record with %zu fields (byte %llu)", nf, (unsigned long long)t->cur_off);
    if (line[fs[1] - 2] == ' ') return BAIL(t, "read name ends with a space (byte %llu)", (unsigned long long)t->cur_off);

    t->n_aligned++;

    int as_seen = 0, multimapped = 0;
    for (size_t f = 12; f < nf; f++) {
        if (FL(f) < 5) continue;
        const uint8_t *p = F(f);
        int64_t v;
        if (p[0] == 'A' && memcmp(p, "AS:i:", 5) == 0) {
            if (parse_int(p + 5, FL(f) - 5, &v) < 0) return BAIL(t, "unsupported AS tag (byte %llu)", (unsigned long long)t->cur_off);
            as_seen = 1;
        } else if (p[0] == 'm' && memcmp(p, "mp:i:", 5) == 0) {
            if (parse_int(p + 5, FL(f) - 5, &v) < 0) return BAIL(t, "unsupported mp tag (byte %llu)", (unsigned long long)t->cur_off);
            if (v == 1) multimapped = 1;
        }
    }
    if (!as_seen) return BAIL(t, "alignment without AS tag (byte %llu)", (unsigned long long)t->cur_off);

    if (c->discard_multimapped && multimapped) { t->n_multi++; return 0; }

    /* The numeric columns are read with int(): plain decimals, possibly signed (vg can report a
       negative path end, which is never used). */
    int64_t v, qs0, qe0, path_start;
    if (parse_int(F(11), FL(11), &v) < 0) return BAIL(t, "unsupported mapping quality (byte %llu)", (unsigned long long)t->cur_off);
    if (v < c->min_mapq) { t->n_lowconf++; return 0; }
    if (parse_int(F(9), FL(9), &v) < 0) return BAIL(t, "unsupported match count (byte %llu)", (unsigned long long)t->cur_off);
    if (v < c->min_identity) { t->n_lowconf++; return 0; }
    if (parse_int(F(1), FL(1), &v) < 0 || parse_int(F(2), FL(2), &qs0) < 0 || parse_int(F(3), FL(3), &qe0) < 0 ||
        parse_int(F(6), FL(6), &v) < 0 || parse_int(F(7), FL(7), &path_start) < 0 || parse_int(F(8), FL(8), &v) < 0 ||
        parse_int(F(10), FL(10), &v) < 0)
        return BAIL(t, "unsupported numeric field (byte %llu)", (unsigned long long)t->cur_off);
    if (qs0 < 0 || path_start < 0)
        return BAIL(t, "negative query or path start (byte %llu)", (unsigned long long)t->cur_off);
    if (path_start > ((int64_t)1 << 40) || qs0 > (int64_t)MAX_ALN_LEN || qe0 > (int64_t)MAX_ALN_LEN || qe0 < -(int64_t)MAX_ALN_LEN)
        return BAIL(t, "coordinate out of range (byte %llu)", (unsigned long long)t->cur_off);

    /* alignment_path_parse() and node replacement */
    {
        const uint8_t *p = F(5), *e = p + FL(5);
        t->npath = 0;
        uint64_t cum = 0;
        if (p == e) return BAIL(t, "empty path (byte %llu)", (unsigned long long)t->cur_off);
        while (p < e) {
            int8_t o;
            if (*p == '>') o = 1;
            else if (*p == '<') o = -1;
            else return BAIL(t, "unsupported path '%.*s' (byte %llu)", (int)(FL(5) > 40 ? 40 : FL(5)), F(5), (unsigned long long)t->cur_off);
            p++;
            const uint8_t *d = p;
            uint64_t id = 0;
            while (p < e && *p >= '0' && *p <= '9') { id = id * 10 + (uint64_t)(*p - '0'); p++; if (p - d > 10) break; }
            if (p == d || p - d > 10 || (p - d > 1 && d[0] == '0') || (p < e && *p != '<' && *p != '>'))
                return BAIL(t, "unsupported path '%.*s' (byte %llu)", (int)(FL(5) > 40 ? 40 : FL(5)), F(5), (unsigned long long)t->cur_off);
            if (id > c->max_id || c->eff[id] == INVALID_ID)
                return BAIL(t, "path node %llu is not in the graph (byte %llu)", (unsigned long long)id, (unsigned long long)t->cur_off);
            if (t->npath + 2 > t->cappath) {
                size_t ncap = t->cappath ? t->cappath * 2 : 256;
                if (ncap > MAX_PATH_NODES + 2) return BAIL(t, "path too long (byte %llu)", (unsigned long long)t->cur_off);
                uint32_t *a = realloc(t->pid, ncap * sizeof(uint32_t));
                if (a) t->pid = a;
                int8_t *b = realloc(t->por, ncap);
                if (b) t->por = b;
                uint64_t *d2 = realloc(t->pcum, (ncap + 1) * sizeof(uint64_t));
                if (d2) t->pcum = d2;
                uint64_t *d3 = realloc(t->pk, ncap * sizeof(uint64_t));
                if (d3) t->pk = d3;
                if (!a || !b || !d2 || !d3) return mg_oom(c, ncap * 24);
                t->cappath = ncap;
            }
            uint32_t eid = c->eff[id];
            uint64_t so = c->seg_off[eid], slen = c->seg_off[eid + 1] - so;
            t->pid[t->npath] = eid; t->por[t->npath] = o; t->pcum[t->npath] = cum;
            /* graph coordinate of path position p on this node: pk + p (forward) or pk - p (reverse) */
            t->pk[t->npath] = o > 0 ? so - cum : so + slen - 1 + cum;
            cum += slen;
            t->npath++;
        }
        t->pcum[t->npath] = cum;
    }

    /* ---- alignment_to_methylation ---- */
    if (!(FL(4) == 1 && F(4)[0] == '+')) return BAIL(t, "alignment strand is not '+' (byte %llu)", (unsigned long long)t->cur_off);
    const uint8_t *cs = NULL, *os = NULL, *bq = NULL;
    size_t ncs = 0, nos = 0, nbq = 0;
    int has_rc = 0;
    uint8_t rct = 0;
    for (size_t f = 12; f < nf; f++) {
        if (FL(f) < 5) continue;
        const uint8_t *p = F(f);
        if (p[2] != ':' || p[3] != 'Z' || p[4] != ':') continue;
        if (p[0] == 'c' && p[1] == 's') { cs = p + 5; ncs = FL(f) - 5; }
        else if (p[0] == 'o' && p[1] == 's') { os = p + 5; nos = FL(f) - 5; }
        else if (p[0] == 'r' && p[1] == 'c') {
            if (FL(f) < 6) return BAIL(t, "empty rc tag (byte %llu)", (unsigned long long)t->cur_off);
            rct = p[5]; has_rc = 1;
        }
        else if (p[0] == 'b' && p[1] == 'q') { bq = p + 5; nbq = FL(f) - 5; }
    }
#undef F
#undef FL
    if (!cs || !os || !has_rc) { t->n_skipped++; return 0; }
    return process_alignment(t, (uint64_t)qs0, qe0, (uint64_t)path_start, cs, ncs, os, nos, bq, nbq, bq != NULL, rct);
}

static inline size_t name_len(const uint8_t *line, size_t n)
{
    const uint8_t *tab = memchr(line, '\t', n);
    return tab ? (size_t)(tab - line) : n;
}

static int set_name(mg_ctx *c, uint8_t **dst, size_t *dlen, size_t *dcap, const uint8_t *line, size_t n)
{
    size_t l = name_len(line, n);
    if (grow(c, dst, dcap, l + 1, 1) < 0) return -1;
    memcpy(*dst, line, l);
    *dlen = l;
    return 0;
}

/*
 * A chunk covers the read groups (runs of records with the same name) that start in [x0, x1).
 * Position the reader on the first group that starts at or after x0. Returns 1, 0 if none, -1.
 */
static int seek_group_start(map_thread *t, uint64_t x0)
{
    mg_ctx *c = t->c;
    lreader *r = &t->lr;
    uint8_t *line; size_t n; uint64_t off;
    int rc;
    if (x0 == 0) { lr_seek(r, 0); return 1; }
    uint64_t back = 1 << 16;
    for (;;) {
        uint64_t y = x0 > back ? x0 - back : 0;
        lr_seek(r, y);
        if (y > 0) {
            rc = lr_skip_line(r, 0);
            if (rc <= 0) return rc;
        }
        int have_prev = 0;
        while (r->base + r->pos < x0) {
            rc = lr_line(r, &line, &n, &off);
            if (rc <= 0) return rc;
            if (set_name(c, &t->pname, &t->pname_len, &t->pname_cap, line, n) < 0) return -1;
            have_prev = 1;
        }
        if (have_prev || y == 0) break;
        back <<= 4;
    }
    for (;;) {
        rc = lr_line(r, &line, &n, &off);
        if (rc <= 0) return rc;
        size_t l = name_len(line, n);
        if (l == t->pname_len && memcmp(line, t->pname, l) == 0) continue;
        r->pos = (size_t)(line - r->buf);
        return 1;
    }
}

static int map_chunk(map_thread *t, uint64_t k)
{
    mg_ctx *c = t->c;
    lreader *r = &t->lr;
    uint64_t x0 = k * c->chunk_size, x1 = x0 + c->chunk_size;
    r->ra_limit = x1 + ((uint64_t)256 << 10); /* a little past the end, for the last read group */
    int rc = seek_group_start(t, x0);
    if (rc < 0) return -1;
    if (rc == 0) return 0;
    int active = 0;
    uint8_t *line; size_t n; uint64_t off;
    for (;;) {
        rc = lr_line(r, &line, &n, &off);
        if (rc < 0) return -1;
        if (rc == 0) break;
        size_t l = name_len(line, n);
        if (!(active && l == t->gname_len && memcmp(line, t->gname, l) == 0)) {
            if (off >= x1) break;
            if (active && flush_group(t) < 0) return -1;
            if (set_name(c, &t->gname, &t->gname_len, &t->gname_cap, line, n) < 0) return -1;
            active = 1;
        }
        t->cur_off = off;
        if (process_line(t, line, n) == -1) return -1;
    }
    if (active && flush_group(t) < 0) return -1;
    return flush_chunk(t, k);
}

static void *map_worker(void *arg)
{
    map_thread *t = arg;
    mg_ctx *c = t->c;
    int fd = open_input(c, c->gaf_path);
    if (fd < 0) return NULL;
    t->bb[0] = calloc(c->nbuckets, sizeof(bbuf));
    t->bb[1] = calloc(c->nbuckets, sizeof(bbuf));
    if (!t->bb[0] || !t->bb[1]) mg_oom(c, 0);
    else if (lr_init(&t->lr, c, fd, c->gaf_size, (size_t)8 << 20) == 0) {
        for (;;) {
            if (atomic_load(&c->err)) break;
            uint64_t k = atomic_fetch_add(&c->next_item, 1);
            if (k >= c->nchunks) break;
            if (map_chunk(t, k) < 0) { no_silent_stop(c); break; }
        }
    }
    lr_close(&t->lr);
    close(fd);
    return NULL;
}

static int cmp_block(const void *x, const void *y)
{
    const blockref *a = x, *b = y;
    if (a->bucket != b->bucket) return (a->bucket > b->bucket) - (a->bucket < b->bucket);
    return (a->chunk > b->chunk) - (a->chunk < b->chunk);
}

static void free_map_thread(map_thread *t, uint32_t nbuckets)
{
    free(t->lr.buf); free(t->gname); free(t->pname); free(t->mev); free(t->gev);
    free(t->pid); free(t->por); free(t->pcum); free(t->pk); free(t->win); free(t->bs); free(t->ph);
    free(t->ib); free(t->stmp);
    free(t->tok); free(t->ind); free(t->wbuf);
    for (int s = 0; s < 2; s++) {
        if (t->bb[s]) {
            for (uint32_t b = 0; b < nbuckets; b++) free(t->bb[s][b].p);
            free(t->bb[s]);
        }
        free(t->touched[s]);
        free(t->idx[s]);
    }
}

int mg_map(mg_ctx *c, const char *gaf_path)
{
    double t0 = now_sec(), c0 = cpu_sec(), s0 = sys_sec();
    map_thread *th = NULL;
    if (!c->seq) { mg_fail(c, MG_ESYS, "graph not loaded"); return atomic_load(&c->err); }
    if (input_size(c, gaf_path, &c->gaf_size) < 0) return atomic_load(&c->err);
    c->gaf_path = gaf_path;

    /* Chunks are the unit of ordering; keep them few enough for a small block index, many enough to balance. */
    uint64_t cs = c->gaf_size / ((uint64_t)c->nthreads * 8 + 1);
    if (cs > ((uint64_t)256 << 20)) cs = (uint64_t)256 << 20;
    if (cs < ((uint64_t)8 << 20)) cs = (uint64_t)8 << 20;
    if (c->tune_chunk_size) cs = c->tune_chunk_size;
    c->chunk_size = cs;
    c->nchunks = (c->gaf_size + cs - 1) / cs;
    if (c->nchunks >= INVALID_ID) { mg_fail(c, MG_EUNSUPPORTED, "alignment file too large"); goto done; }

    c->spill_fd = malloc(sizeof(int) * (size_t)c->nthreads);
    th = calloc((size_t)c->nthreads, sizeof *th);
    if (!c->spill_fd || !th) { mg_oom(c, 0); goto done; }
    for (int i = 0; i < c->nthreads; i++) c->spill_fd[i] = -1;
    for (int i = 0; i < c->nthreads; i++) {
        char fn[4200];
        snprintf(fn, sizeof fn, "%s/" MG_PROGRAM_NAME ".tmp.XXXXXX", c->tmp_dir);
        c->spill_fd[i] = mkstemp(fn);
        if (c->spill_fd[i] < 0) { mg_fail(c, MG_ESYS, "cannot create a temporary file in %s: %s", c->tmp_dir, strerror(errno)); goto done; }
        /* Unlinked right away: the space is returned as soon as the process ends, however it ends. */
        unlink(fn);
        th[i].c = c; th[i].tid = i;
    }
    atomic_store(&c->next_item, 0);
    atomic_store(&c->n_unsupported, 0);
    run_threads(c, map_worker, th, sizeof *th);
    if (!atomic_load(&c->err) && atomic_load(&c->n_unsupported))
        mg_fail(c, MG_EUNSUPPORTED, "%llu alignment records are not supported",
                (unsigned long long)atomic_load(&c->n_unsupported));
    if (!atomic_load(&c->err)) check_input_end(c, gaf_path, c->gaf_size);
    if (atomic_load(&c->err)) goto done;

    for (int i = 0; i < c->nthreads; i++) {
        c->n_aligned += th[i].n_aligned; c->n_multimapped += th[i].n_multi; c->n_lowconf += th[i].n_lowconf;
        c->n_skipped += th[i].n_skipped; c->n_groups += th[i].n_groups;
    }
    for (int s = 0; s < 2; s++) {
        uint64_t nb = 0;
        for (int i = 0; i < c->nthreads; i++) { nb += th[i].nidx[s]; c->spill_bytes[s] += th[i].bytes[s]; c->nevents[s] += th[i].events[s]; }
        c->blocks[s] = malloc(sizeof(blockref) * (nb ? nb : 1));
        c->bucket_start[s] = calloc((size_t)c->nbuckets + 1, sizeof(uint64_t));
        if (!c->blocks[s] || !c->bucket_start[s]) { mg_oom(c, 0); goto done; }
        uint64_t o = 0;
        for (int i = 0; i < c->nthreads; i++) {
            if (th[i].nidx[s]) memcpy(c->blocks[s] + o, th[i].idx[s], sizeof(blockref) * th[i].nidx[s]);
            o += th[i].nidx[s];
        }
        qsort(c->blocks[s], nb, sizeof(blockref), cmp_block);
        c->nblocks[s] = nb;
        for (uint64_t i = 0; i < nb; i++) c->bucket_start[s][c->blocks[s][i].bucket + 1]++;
        for (uint32_t b = 0; b < c->nbuckets; b++) c->bucket_start[s][b + 1] += c->bucket_start[s][b];
    }

done:
    if (th) {
        for (int i = 0; i < c->nthreads; i++) free_map_thread(&th[i], c->nbuckets);
        free(th);
    }
    c->gaf_path = NULL;
    c->t_map = now_sec() - t0;
    c->cpu_map = cpu_sec() - c0;
    c->sys_map = sys_sec() - s0;
    return atomic_load(&c->err);
}

/* ------------------------------------------------------------------------- */
/* reduce                                                                     */
/* ------------------------------------------------------------------------- */

struct ordrec { uint64_t key; uint64_t idx; uint32_t len; };
struct slice { uint64_t key; uint64_t len; uint64_t dst; }; /* key: thread << 44 | file offset */
#define SLICE_OFFSET_MASK ((((uint64_t)1) << 44) - 1)

typedef struct {
    mg_ctx *c;
    uint64_t *mark;                       /* genotype: sites worth looking at */
    uint64_t *sel; size_t capsel;         /* genotype: their observations, (position << 16) | (base << 8) | quality */
    uint64_t *seltmp; size_t capseltmp;
    uint32_t *hist;                       /* methylation: counts per (position, context, state) */
    char *out; size_t outcap;
} red_thread;

static int cmp_ord(const void *x, const void *y)
{
    uint64_t a = ((const struct ordrec *)x)->key, b = ((const struct ordrec *)y)->key;
    return (a > b) - (a < b);
}

/*
 * The records are read back in passes. A pass takes as many consecutive buckets as fit in
 * about 1 GiB. A map thread wrote the blocks of one chunk back to back in bucket order, so the
 * part of a chunk that belongs to the pass is one contiguous piece of a temporary file: the
 * pass is read with a few thousand large reads instead of one small read per block (which a
 * busy or disk-based file system handles badly). All threads then work on the buckets of the
 * pass from memory.
 */
static int plan_pass(mg_ctx *c, int stream, uint32_t b0)
{
    const uint64_t target = c->tune_pass_bytes ? c->tune_pass_bytes : (uint64_t)1 << 30;
    uint32_t b = b0;
    uint64_t bytes = 0;
    while (b < c->nbuckets) {
        uint64_t bb = 0;
        for (uint64_t i = c->bucket_start[stream][b]; i < c->bucket_start[stream][b + 1]; i++) bb += c->blocks[stream][i].len;
        if (b > b0 && bytes + bb > target) break;
        bytes += bb; b++;
    }
    const uint64_t i0 = c->bucket_start[stream][b0], i1 = c->bucket_start[stream][b];
    const size_t nb = (size_t)(i1 - i0);
    c->pass_b0 = b0; c->pass_b1 = b; c->nslices = 0;
    if (grow(c, &c->pass_buf, &c->pass_cap, (size_t)bytes + 16, 1) < 0) return -1;
    memset(c->pass_buf + bytes, 0, 16); /* room for a decoder to notice a damaged last record safely */
    if (nb == 0) return 0;
    if (grow(c, &c->pord, &c->cappord, nb, sizeof(struct ordrec)) < 0) return -1;
    for (size_t i = 0; i < nb; i++) {
        const blockref *br = &c->blocks[stream][i0 + i];
        c->pord[i].key = ((uint64_t)br->tid << 44) | br->off;
        c->pord[i].idx = i0 + i;
        c->pord[i].len = br->len;
    }
    qsort(c->pord, nb, sizeof(struct ordrec), cmp_ord);
    uint64_t o = 0;
    for (size_t i = 0; i < nb;) {
        const uint64_t tid = c->pord[i].key >> 44, off = c->pord[i].key & SLICE_OFFSET_MASK;
        uint64_t run = 0;
        size_t j = i;
        while (j < nb && (c->pord[j].key >> 44) == tid && (c->pord[j].key & SLICE_OFFSET_MASK) == off + run) {
            c->block_pos[c->pord[j].idx] = o + run;
            run += c->pord[j].len;
            j++;
        }
        if (grow(c, &c->slices, &c->capslices, c->nslices + 1, sizeof(struct slice)) < 0) return -1;
        c->slices[c->nslices].key = c->pord[i].key;
        c->slices[c->nslices].len = run;
        c->slices[c->nslices].dst = o;
        c->nslices++;
        o += run;
        i = j;
    }
    return 0;
}

static void *pass_read_worker(void *arg)
{
    red_thread *t = arg;
    mg_ctx *c = t->c;
    for (;;) {
        if (atomic_load(&c->err)) break;
        uint64_t i = atomic_fetch_add(&c->next_item, 1);
        if (i >= c->nslices) break;
        const struct slice *sl = &c->slices[i];
        if (pread_full(c, c->spill_fd[sl->key >> 44], c->pass_buf + sl->dst, (size_t)sl->len, sl->key & SLICE_OFFSET_MASK) < 0) break;
    }
    return NULL;
}

static void free_pass(mg_ctx *c)
{
    free(c->pass_buf); c->pass_buf = NULL; c->pass_cap = 0;
    free(c->block_pos); c->block_pos = NULL;
    free(c->slices); c->slices = NULL; c->nslices = 0; c->capslices = 0;
    free(c->pord); c->pord = NULL; c->cappord = 0;
}

/* The temporary records did not read back as they were written (disk trouble): stop, never guess. */
static int corrupt_records(mg_ctx *c, uint32_t bucket)
{
    return mg_fail(c, MG_ESYS, "temporary data of bucket %u is damaged", bucket);
}

/* Segment that contains graph coordinate g (segments are laid out in id order). */
static inline uint32_t seg_of(const mg_ctx *c, uint64_t g)
{
    uint64_t lo = 0, hi = (uint64_t)c->max_id + 1;
    while (hi - lo > 1) {
        uint64_t mid = lo + (hi - lo) / 2;
        if (c->seg_off[mid] <= g) lo = mid; else hi = mid;
    }
    return (uint32_t)lo;
}

static int emit_site(mg_ctx *c, uint32_t bucket, size_t *cap, const mg_site *s)
{
    if (c->nrecs[bucket] + 1 > *cap) {
        size_t ncap = *cap ? *cap * 2 : 256;
        mg_site *np = realloc(c->recs[bucket], ncap * sizeof(mg_site));
        if (!np) return mg_oom(c, ncap * sizeof(mg_site));
        c->recs[bucket] = np; *cap = ncap;
    }
    c->recs[bucket][c->nrecs[bucket]++] = *s;
    return 0;
}

/* Stable sort of packed observations by their position (the bits above the low 16). */
static void sort_by_position(uint64_t *a, uint64_t *tmp, size_t n, int shift)
{
    const int bits = (shift + 1) / 2;
    const uint32_t radix = (uint32_t)1 << bits;
    size_t count[4097];
    uint64_t *src = a, *dst = tmp;
    for (int pass = 0; pass < 2; pass++) {
        const int sh = 16 + pass * bits;
        memset(count, 0, sizeof(size_t) * ((size_t)radix + 1));
        for (size_t i = 0; i < n; i++) count[((src[i] >> sh) & (radix - 1)) + 1]++;
        for (uint32_t i = 0; i < radix; i++) count[i + 1] += count[i];
        for (size_t i = 0; i < n; i++) dst[count[(src[i] >> sh) & (radix - 1)]++] = src[i];
        uint64_t *x = src; src = dst; dst = x;
    }
    /* two passes: the result is back in a */
}

/*
 * merge_genotype_func() for one bucket. Every site gets its observations in input order; the two
 * most frequent bases are picked as sorted(..., reverse=True)[:2] does (ties keep first-seen order).
 *
 * Only a site with at least one read showing the converted base (T for C, A for G) can be
 * reported, so a first pass marks those sites and a second pass collects their observations.
 */
static int reduce_g_bucket(red_thread *t, uint32_t bucket)
{
    mg_ctx *c = t->c;
    uint64_t b0 = c->bucket_start[STREAM_G][bucket], b1 = c->bucket_start[STREAM_G][bucket + 1];
    if (b0 == b1) return 0;
    const uint32_t npos = (uint32_t)1 << c->shift;
    const uint64_t gbase = (uint64_t)bucket << c->shift;
    const uint32_t nvalid = c->total_len - gbase < npos ? (uint32_t)(c->total_len - gbase) : npos; /* positions inside the graph */
    const uint8_t *ref = c->seq + gbase;
    uint64_t *mark = t->mark;
    memset(mark, 0, sizeof(uint64_t) * (((size_t)npos + 63) / 64));

    size_t nsel = 0, nmarked = 0;
    for (int pass = 0; pass < 2; pass++) {
        for (uint64_t i = b0; i < b1; i++) {
            const uint8_t *p = c->pass_buf + c->block_pos[i];
            const uint8_t *e = p + c->blocks[STREAM_G][i].len;
            uint32_t last = 0;
            uint8_t qt[3] = {0, 0, 0};
            unsigned nq = 0;
            while (p < e) {
                uint32_t pos;
                const uint8_t head = *p++;
                const unsigned code = head & 3;
                if ((head >> 2) != 63) pos = last + (head >> 2);
                else { pos = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16); p += 3; }
                if (pos >= nvalid) return corrupt_records(c, bucket);
                last = pos;
                if (pass == 0) {
                    /* only a base that differs from the segment can be the converted base */
                    if (code == 3 && (*p++ & 0x80)) {
                        uint8_t alt = *p++;
                        if (alt == (ref[pos] == 'C' ? 'T' : 'A')) { mark[pos >> 6] |= (uint64_t)1 << (pos & 63); nmarked++; }
                    }
                } else {
                    uint8_t q, alt = ref[pos];
                    if (code < 3) {
                        q = qt[code];
                    } else {
                        q = *p++;
                        if (q & 0x80) { q &= 0x7f; alt = *p++; }
                        if (nq < 3 && !(nq > 0 && qt[0] == q) && !(nq > 1 && qt[1] == q)) qt[nq++] = q;
                    }
                    if ((mark[pos >> 6] >> (pos & 63)) & 1) {
                        if (nsel + 1 > t->capsel) {
                            if (grow(c, &t->sel, &t->capsel, nsel + 1, sizeof(uint64_t)) < 0) return -1;
                        }
                        t->sel[nsel++] = ((uint64_t)pos << 16) | ((uint64_t)alt << 8) | q;
                    }
                }
            }
            if (p != e) return corrupt_records(c, bucket);
        }
        if (pass == 0 && nmarked == 0) return 0;
    }
    if (nsel == 0) return 0;
    if (grow(c, &t->seltmp, &t->capseltmp, nsel, sizeof(uint64_t)) < 0) return -1;
    sort_by_position(t->sel, t->seltmp, nsel, c->shift);

    /* The products below are plain left-to-right double multiplications, one read at a time,
       exactly like the loop in merge_genotype_func(). */
    const double *P = c->phred_prob, *Q = c->phred_comp;
    const uint64_t *sel = t->sel;
    size_t cap = 0;
    uint32_t sid = 0;
    int have_sid = 0;
    for (size_t s0 = 0; s0 < nsel;) {
        const uint32_t pos = (uint32_t)(sel[s0] >> 16);
        size_t s1 = s0 + 1;
        while (s1 < nsel && (uint32_t)(sel[s1] >> 16) == pos) s1++;
        const uint64_t *ev = sel + s0;
        const size_t n = s1 - s0;
        s0 = s1;
        if (n > 0x7FFFFFFFu) return mg_fail(c, MG_EUNSUPPORTED, "coverage counter overflow"); /* counts are 32 bits */
#define ALT(x) ((uint8_t)((x) >> 8))
        uint8_t r = ref[pos];
        uint8_t conv = r == 'C' ? 'T' : 'A';
        size_t i;

        uint8_t alts[128];
        uint32_t ac[128];
        int na = 0;
        alts[0] = 0; ac[0] = 0;
        for (i = 0; i < n; i++) {
            uint8_t a = ALT(ev[i]);
            int j;
            for (j = 0; j < na; j++) if (alts[j] == a) break;
            if (j == na) { alts[na] = a; ac[na] = 0; na++; }
            ac[j]++;
        }
        int t0 = 0, t1 = -1;
        for (int j = 1; j < na; j++) if (ac[j] > ac[t0]) t0 = j;
        for (int j = 0; j < na; j++) {
            if (j == t0) continue;
            if (t1 < 0 || ac[j] > ac[t1]) t1 = j;
        }
        if (alts[t0] != conv && !(t1 >= 0 && alts[t1] == conv)) continue;
        uint32_t combined = ac[t0] + (t1 >= 0 ? ac[t1] : 0);
        if ((int64_t)combined < c->cov_threshold) continue;
        uint32_t ref_count = 0, conv_count = 0;
        for (int j = 0; j < na; j++) {
            if (alts[j] == r) ref_count = ac[j];
            if (alts[j] == conv) conv_count = ac[j];
        }

        mg_site s;
        memset(&s, 0, sizeof s);
        s.g = gbase + pos;
        s.ref = (char)r;
        s.a0 = (char)alts[t0];
        s.a1 = t1 >= 0 ? (char)alts[t1] : 0;
        s.ref_count = ref_count; s.conv_count = conv_count; s.combined = combined;
        if (conv_count == combined) {
            s.kind = 0;
        } else if (alts[t0] != r && !(t1 >= 0 && alts[t1] == r)) {
            s.kind = 1;
        } else {
            double l0 = 1.0 / 3.0, l1 = 1.0 / 3.0;
            for (i = 0; i < n; i++)
                if (ALT(ev[i]) == r) { const unsigned q = ev[i] & 0x7f; l1 *= P[q]; l0 *= Q[q]; }
            for (i = 0; i < n; i++)
                if (ALT(ev[i]) == conv) { const unsigned q = ev[i] & 0x7f; l1 *= Q[q]; l0 *= P[q]; }
            /* x -> x / sum is monotonic, so a site can only be reported when l1 > l0 already holds here */
            if (!(l1 > l0)) continue;
            s.kind = 2; s.l0 = l0; s.l1 = l1;
        }
#undef ALT
        if (!have_sid) { sid = seg_of(c, s.g); have_sid = 1; }
        while (c->seg_off[sid + 1] <= s.g) sid++;
        s.seg_id = sid;
        s.seg_pos = (uint32_t)(s.g - c->seg_off[sid]);
        if (emit_site(c, bucket, &cap, &s) < 0) return -1;
    }
    return 0;
}

static void *reduce_g_worker(void *arg)
{
    red_thread *t = arg;
    mg_ctx *c = t->c;
    if (!t->mark) t->mark = malloc(sizeof(uint64_t) * ((((size_t)1 << c->shift) + 63) / 64));
    if (!t->mark) { mg_oom(c, 0); return NULL; }
    for (;;) {
        if (atomic_load(&c->err)) break;
        uint64_t b = c->pass_b0 + atomic_fetch_add(&c->next_item, 1);
        if (b >= c->pass_b1) break;
        if (reduce_g_bucket(t, (uint32_t)b) < 0) { no_silent_stop(c); break; }
    }
    return NULL;
}

int mg_reduce_g(mg_ctx *c, const double *phred_prob)
{
    double t0 = now_sec(), c0 = cpu_sec(), s0 = sys_sec();
    if (!c->blocks[STREAM_G]) { mg_fail(c, MG_ESYS, "map phase has not run"); return atomic_load(&c->err); }
    c->phred_prob = phred_prob;
    for (int i = 0; i < 128; i++) c->phred_comp[i] = 1.0 - phred_prob[i];
    c->recs = calloc(c->nbuckets, sizeof(mg_site *));
    c->nrecs = calloc(c->nbuckets, sizeof(uint64_t));
    c->block_pos = malloc(sizeof(uint64_t) * (c->nblocks[STREAM_G] ? c->nblocks[STREAM_G] : 1));
    red_thread *th = calloc((size_t)c->nthreads, sizeof *th);
    if (!c->recs || !c->nrecs || !c->block_pos || !th) {
        mg_oom(c, 0);
    } else {
        for (int i = 0; i < c->nthreads; i++) th[i].c = c;
        for (uint32_t b0 = 0; b0 < c->nbuckets; b0 = c->pass_b1) {
            if (plan_pass(c, STREAM_G, b0) < 0) break;
            atomic_store(&c->next_item, 0);
            if (run_threads(c, pass_read_worker, th, sizeof *th) < 0) break;
            atomic_store(&c->next_item, 0);
            if (run_threads(c, reduce_g_worker, th, sizeof *th) < 0) break;
        }
        for (int i = 0; i < c->nthreads; i++) { free(th[i].mark); free(th[i].sel); free(th[i].seltmp); }
    }
    free(th);
    free_pass(c);
    c->t_reduce_g = now_sec() - t0;
    c->cpu_reduce_g = cpu_sec() - c0;
    c->sys_reduce_g = sys_sec() - s0;
    return atomic_load(&c->err);
}

uint64_t mg_bucket_records(mg_ctx *c, uint32_t bucket, const mg_site **out)
{
    if (!c->recs || bucket >= c->nbuckets) { *out = NULL; return 0; }
    *out = c->recs[bucket];
    return c->nrecs[bucket];
}

static inline char *put_u64(char *p, uint64_t v)
{
    char tmp[24];
    int n = 0;
    do { tmp[n++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (n) *p++ = tmp[--n];
    return p;
}

static const char *const CAT_NAME[4] = {"CG", "CHG", "CHH", "U"};
static const int CAT_LEN[4] = {2, 3, 3, 1};

/* merge_methylation_func() plus the output lines of extraction_merge_and_cleanup_by_split() for one bucket. */
static int reduce_m_bucket(red_thread *t, uint32_t bucket, char **out, size_t *out_len, uint64_t *nlines)
{
    mg_ctx *c = t->c;
    *out = NULL; *out_len = 0; *nlines = 0;
    uint64_t b0 = c->bucket_start[STREAM_M][bucket], b1 = c->bucket_start[STREAM_M][bucket + 1];
    if (b0 == b1) return 0;
    const uint32_t npos = (uint32_t)1 << c->shift;
    const uint64_t gbase = (uint64_t)bucket << c->shift;
    const uint32_t nvalid = c->total_len - gbase < npos ? (uint32_t)(c->total_len - gbase) : npos; /* positions inside the graph */
    uint32_t *hist = t->hist;
    memset(hist, 0, sizeof(uint32_t) * ((size_t)npos << 3));

    for (uint64_t i = b0; i < b1; i++) {
        const uint8_t *p = c->pass_buf + c->block_pos[i];
        const uint8_t *e = p + c->blocks[STREAM_M][i].len;
        uint32_t last = 0;
        while (p < e) {
            uint8_t b = *p++;
            uint32_t d = b >> 3, pos;
            if (d != 31) pos = last + d;
            else { pos = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16); p += 3; }
            if (pos >= nvalid) return corrupt_records(c, bucket);
            last = pos;
            uint32_t *h = &hist[((size_t)pos << 3) | (b & 7)];
            if (*h == 0xFFFFFFFFu) return mg_fail(c, MG_EUNSUPPORTED, "coverage counter overflow");
            (*h)++;
        }
        if (p != e) return corrupt_records(c, bucket);
    }

    /* exclusion list: sites reported in genotype.info.txt */
    const uint64_t *ex = c->excl;
    uint64_t exn = c->nexcl, exi = 0;
    {
        uint64_t lo = 0, hi = exn;
        while (lo < hi) { uint64_t mid = lo + (hi - lo) / 2; if (ex[mid] < gbase) lo = mid + 1; else hi = mid; }
        exi = lo;
    }

    size_t o = 0;
    uint64_t lines = 0;
    uint32_t sid = 0;
    int have_sid = 0;
    for (uint32_t pos = 0; pos < npos; pos++) {
        const uint32_t *hz = &hist[(size_t)pos << 3];
        if ((hz[0] | hz[1] | hz[2] | hz[3] | hz[4] | hz[5] | hz[6] | hz[7]) == 0) continue;
        uint64_t g = gbase + pos;
        while (exi < exn && ex[exi] < g) exi++;
        if (exi < exn && ex[exi] == g) continue;
        if (!have_sid) { sid = seg_of(c, g); have_sid = 1; }
        while (c->seg_off[sid + 1] <= g) sid++;
        uint64_t spos = g - c->seg_off[sid];
        char strand = c->seq[g] == 'C' ? '+' : '-';
        const uint32_t *h = &hist[(size_t)pos << 3];
        for (int cat = 0; cat < 4; cat++) {
            uint64_t u = h[cat * 2], m = h[cat * 2 + 1];
            if (u + m == 0) continue;
            if (o + 160 > t->outcap) {
                size_t ncap = t->outcap ? t->outcap * 2 : ((size_t)4 << 20);
                char *nb = realloc(t->out, ncap);
                if (!nb) return mg_oom(c, ncap);
                t->out = nb; t->outcap = ncap;
            }
            char *w = t->out + o;
            w = put_u64(w, sid); *w++ = '\t';
            w = put_u64(w, spos); *w++ = '\t';
            *w++ = strand; *w++ = '\t';
            memcpy(w, CAT_NAME[cat], (size_t)CAT_LEN[cat]); w += CAT_LEN[cat]; *w++ = '\t';
            w = put_u64(w, u); *w++ = '\t';
            w = put_u64(w, m); *w++ = '\t';
            uint64_t cov = u + m;
            w = put_u64(w, cov); *w++ = '\t';
            if (cov <= c->ratio_max) {
                uint64_t idx = (cov - 1) * (cov + 2) / 2 + m;
                uint32_t a = c->ratio_off[idx], b = c->ratio_off[idx + 1];
                memcpy(w, c->ratio_blob + a, b - a); w += b - a;
            } else {
                int n = c->ratio_cb(m, cov, w);
                if (n <= 0 || n > 40) return mg_fail(c, MG_ESYS, "cannot format methylation level");
                w += n;
            }
            *w++ = '\n';
            o = (size_t)(w - t->out);
            lines++;
        }
    }
    if (o) {
        char *res = malloc(o);
        if (!res) return mg_oom(c, o);
        memcpy(res, t->out, o);
        *out = res; *out_len = o;
    }
    *nlines = lines;
    return 0;
}

static void *reduce_m_worker(void *arg)
{
    red_thread *t = arg;
    mg_ctx *c = t->c;
    /* how far (in buckets) a worker may start ahead of the writers */
    const uint32_t window = (uint32_t)c->nthreads * 2 + 4;
    if (!t->hist) t->hist = big_alloc(sizeof(uint32_t) * ((size_t)8 << c->shift));
    if (!t->hist) mg_oom(c, 0);
    for (;;) {
        if (!t->hist || atomic_load(&c->err)) break;
        uint64_t b = c->pass_b0 + atomic_fetch_add(&c->next_item, 1);
        if (b >= c->pass_b1) break;
        pthread_mutex_lock(&c->out_mu);
        while (b >= (uint64_t)c->out_written + window && !atomic_load(&c->err)) pthread_cond_wait(&c->out_cv, &c->out_mu);
        pthread_mutex_unlock(&c->out_mu);
        char *out = NULL; size_t len = 0; uint64_t lines = 0;
        int rc = atomic_load(&c->err) ? -1 : reduce_m_bucket(t, (uint32_t)b, &out, &len, &lines);
        if (rc < 0) no_silent_stop(c);
        pthread_mutex_lock(&c->out_mu);
        c->out_buf[b] = out; c->out_len[b] = len; c->out_done[b] = 1;
        while (c->off_next < c->nbuckets && c->out_done[c->off_next]) {
            c->out_off[c->off_next] = c->off_cur;
            c->off_cur += c->out_len[c->off_next];
            c->off_next++;
        }
        pthread_cond_broadcast(&c->out_cv);
        pthread_mutex_unlock(&c->out_mu);
        if (rc < 0) break;
        atomic_fetch_add(&c->out_lines, lines);
    }
    /* wake everybody up if this worker stops on an error */
    pthread_mutex_lock(&c->out_mu);
    pthread_cond_broadcast(&c->out_cv);
    pthread_mutex_unlock(&c->out_mu);
    return NULL;
}

/* Writers put finished buckets at their final place in the file, several at a time. */
static void *reduce_m_writer(void *arg)
{
    mg_ctx *c = arg;
    for (;;) {
        pthread_mutex_lock(&c->out_mu);
        while (c->wr_next < c->nbuckets && c->wr_next >= c->off_next && !atomic_load(&c->err))
            pthread_cond_wait(&c->out_cv, &c->out_mu);
        if (c->wr_next >= c->nbuckets || atomic_load(&c->err)) { pthread_mutex_unlock(&c->out_mu); break; }
        const uint32_t b = c->wr_next++;
        char *buf = c->out_buf[b];
        const size_t len = c->out_len[b];
        const uint64_t off = c->out_off[b];
        c->out_buf[b] = NULL;
        pthread_mutex_unlock(&c->out_mu);
        if (len) pwrite_full(c, c->out_fd, buf, len, off);
        free(buf);
        pthread_mutex_lock(&c->out_mu);
        c->out_wr[b] = 1;
        while (c->out_written < c->nbuckets && c->out_wr[c->out_written]) c->out_written++;
        pthread_cond_broadcast(&c->out_cv);
        pthread_mutex_unlock(&c->out_mu);
    }
    pthread_mutex_lock(&c->out_mu);
    pthread_cond_broadcast(&c->out_cv);
    pthread_mutex_unlock(&c->out_mu);
    return NULL;
}

/*
 * Write the methylation table. `excl` holds the (ascending) graph coordinates to leave out.
 * Methylation levels are text supplied by the caller: a table for coverage <= ratio_max and a
 * callback above that (pynum.c formats them the way Python prints a float).
 */
int mg_reduce_m(mg_ctx *c, const char *out_path, const uint64_t *excl, uint64_t nexcl,
                const uint32_t *ratio_off, const char *ratio_blob, uint32_t ratio_max, mg_ratio_cb cb,
                uint64_t *nlines)
{
    double t0 = now_sec(), c0 = cpu_sec(), s0 = sys_sec();
    if (!c->blocks[STREAM_M]) { mg_fail(c, MG_ESYS, "map phase has not run"); return atomic_load(&c->err); }
    c->excl = excl; c->nexcl = nexcl;
    c->ratio_off = ratio_off; c->ratio_blob = ratio_blob; c->ratio_max = ratio_max; c->ratio_cb = cb;
    c->out_fd = open(out_path, O_WRONLY | O_CREAT | O_TRUNC, 0666);
    if (c->out_fd < 0) { mg_fail(c, MG_ESYS, "cannot create %s: %s", out_path, strerror(errno)); return atomic_load(&c->err); }
    c->out_buf = calloc(c->nbuckets, sizeof(char *));
    c->out_len = calloc(c->nbuckets, sizeof(size_t));
    c->out_off = calloc(c->nbuckets, sizeof(uint64_t));
    c->out_done = calloc(c->nbuckets, 1);
    c->out_wr = calloc(c->nbuckets, 1);
    c->block_pos = malloc(sizeof(uint64_t) * (c->nblocks[STREAM_M] ? c->nblocks[STREAM_M] : 1));
    red_thread *th = calloc((size_t)c->nthreads, sizeof *th);
    if (!c->out_buf || !c->out_len || !c->out_off || !c->out_done || !c->out_wr || !c->block_pos || !th) { mg_oom(c, 0); goto done; }
    c->out_written = 0; c->off_next = 0; c->off_cur = 0; c->wr_next = 0;
    atomic_store(&c->out_lines, 0);
    for (int i = 0; i < c->nthreads; i++) th[i].c = c;
    enum { MAX_WRITERS = 4 };
    pthread_t wr[MAX_WRITERS];
    int nwr = 0;
    while (nwr < MAX_WRITERS && nwr < c->nthreads) {
        if (pthread_create(&wr[nwr], NULL, reduce_m_writer, c) != 0) break;
        nwr++;
    }
    if (nwr == 0) mg_fail(c, MG_ESYS, "cannot start writer thread");
    else for (uint32_t b0 = 0; b0 < c->nbuckets; b0 = c->pass_b1) {
        if (plan_pass(c, STREAM_M, b0) < 0) break;
        atomic_store(&c->next_item, 0);
        if (run_threads(c, pass_read_worker, th, sizeof *th) < 0) break;
        atomic_store(&c->next_item, 0);
        if (run_threads(c, reduce_m_worker, th, sizeof *th) < 0) break;
    }
    pthread_mutex_lock(&c->out_mu);
    pthread_cond_broadcast(&c->out_cv);
    pthread_mutex_unlock(&c->out_mu);
    for (int i = 0; i < nwr; i++) pthread_join(wr[i], NULL);
    if (nlines) *nlines = atomic_load(&c->out_lines);

done:
    if (th) for (int i = 0; i < c->nthreads; i++) { free(th[i].hist); free(th[i].out); }
    free_pass(c);
    if (c->out_buf) for (uint32_t b = 0; b < c->nbuckets; b++) free(c->out_buf[b]);
    free(c->out_buf); free(c->out_len); free(c->out_off); free(c->out_done); free(c->out_wr); free(th);
    c->out_buf = NULL; c->out_len = NULL; c->out_off = NULL; c->out_done = NULL; c->out_wr = NULL;
    if (close(c->out_fd) < 0 && !atomic_load(&c->err)) mg_fail(c, MG_ESYS, "cannot write %s: %s", out_path, strerror(errno));
    c->out_fd = -1;
    c->t_reduce_m = now_sec() - t0;
    c->cpu_reduce_m = cpu_sec() - c0;
    c->sys_reduce_m = sys_sec() - s0;
    return atomic_load(&c->err);
}

/* ------------------------------------------------------------------------- */
/* life cycle and accessors                                                   */
/* ------------------------------------------------------------------------- */

int mg_abi_version(void) { return MG_ABI_VERSION; }
int mg_site_size(void) { return (int)sizeof(mg_site); }

mg_ctx *mg_create(int nthreads, const char *tmp_dir)
{
    pthread_once(&g_once, init_tables);
    mg_ctx *c = calloc(1, sizeof *c);
    if (!c) return NULL;
    c->nthreads = nthreads < 1 ? 1 : (nthreads > 1024 ? 1024 : nthreads);
    snprintf(c->tmp_dir, sizeof c->tmp_dir, "%s", tmp_dir && tmp_dir[0] ? tmp_dir : ".");
    c->min_identity = 20; c->min_mapq = 0; c->discard_multimapped = 1; c->cg_only = 1; c->do_gcall = 0;
    c->phred_min = 20; c->cov_threshold = 3;
    c->out_fd = -1;
    pthread_mutex_init(&c->err_mu, NULL);
    pthread_mutex_init(&c->out_mu, NULL);
    pthread_cond_init(&c->out_cv, NULL);
    atomic_store(&c->err, 0);
    return c;
}

/* The four thresholds are compared with integers read from the input; the caller keeps them within +-10^18. */
void mg_set_options(mg_ctx *c, int64_t min_identity, int64_t min_mapq, int discard_multimapped, int cg_only,
                    int do_gcall, int64_t phred_min, int64_t cov_threshold)
{
    c->min_identity = min_identity; c->min_mapq = min_mapq; c->discard_multimapped = discard_multimapped;
    c->cg_only = cg_only; c->do_gcall = do_gcall; c->phred_min = phred_min; c->cov_threshold = cov_threshold;
}

/*
 * How Python would decode the GFA file: 1 when open() reads it as strict UTF-8. With 0 (the
 * default) the encoding counts as unknown and a file with anything but ASCII in it is refused.
 */
void mg_set_text_encoding(mg_ctx *c, int utf8) { c->text_utf8 = utf8 != 0; }

/*
 * Testing aid: force the size of the alignment chunks (bytes), of the coordinate buckets (bits)
 * and of a reduce pass (bytes of records). The result does not depend on any of them; small
 * values exercise every boundary case. 0, or a value out of range, means automatic.
 */
void mg_set_tuning(mg_ctx *c, uint64_t chunk_size, int bucket_bits, uint64_t pass_bytes)
{
    const uint64_t limit = (uint64_t)1 << 40;
    c->tune_chunk_size = chunk_size <= limit ? chunk_size : 0;
    c->tune_shift = (bucket_bits >= 4 && bucket_bits <= 24) ? bucket_bits : 0;
    c->tune_pass_bytes = pass_bytes <= limit ? pass_bytes : 0;
}

/* Ask for transparent huge pages for the large tables (off by default, see big_alloc()). */
void mg_set_hugepages(int on) { g_hugepages = on; }

/* Diagnostic aid: go through the whole alignment file and list the records the kernel refuses. */
void mg_set_survey(mg_ctx *c, int on) { c->survey = on; }

void mg_destroy(mg_ctx *c)
{
    if (!c) return;
    if (c->spill_fd) {
        for (int i = 0; i < c->nthreads; i++) if (c->spill_fd[i] >= 0) close(c->spill_fd[i]);
        free(c->spill_fd);
    }
    if (c->recs) {
        for (uint32_t b = 0; b < c->nbuckets; b++) free(c->recs[b]);
        free(c->recs);
    }
    free(c->nrecs);
    for (int s = 0; s < 2; s++) { free(c->blocks[s]); free(c->bucket_start[s]); }
    free_pass(c);
    free(c->seg_off); free(c->eff); free(c->seq);
    pthread_mutex_destroy(&c->err_mu);
    pthread_mutex_destroy(&c->out_mu);
    pthread_cond_destroy(&c->out_cv);
    free(c);
}

const char *mg_errmsg(mg_ctx *c) { return c->errmsg; }

/* Ask the running phase to stop at the next chunk or bucket boundary. */
void mg_cancel(mg_ctx *c)
{
    mg_fail(c, MG_ESYS, "interrupted");
    pthread_mutex_lock(&c->out_mu);
    pthread_cond_broadcast(&c->out_cv);
    pthread_mutex_unlock(&c->out_mu);
}
int mg_errcode(mg_ctx *c) { return atomic_load(&c->err); }
uint32_t mg_nbuckets(mg_ctx *c) { return c->nbuckets; }
uint32_t mg_max_id(mg_ctx *c) { return c->max_id; }

/* out[0..23]: counters and timings, see kernel.h */
void mg_stats(mg_ctx *c, double *out)
{
    out[0] = (double)c->n_aligned; out[1] = (double)c->n_multimapped; out[2] = (double)c->n_lowconf;
    out[3] = (double)c->n_skipped; out[4] = (double)c->n_groups;
    out[5] = (double)c->nevents[0]; out[6] = (double)c->nevents[1];
    out[7] = (double)c->spill_bytes[0]; out[8] = (double)c->spill_bytes[1];
    out[9] = (double)c->nseg; out[10] = (double)c->total_len;
    out[11] = c->t_gfa; out[12] = c->t_map; out[13] = c->t_reduce_g; out[14] = c->t_reduce_m;
    out[15] = (double)c->nchunks;
    out[16] = c->cpu_gfa; out[17] = c->cpu_map; out[18] = c->cpu_reduce_g; out[19] = c->cpu_reduce_m;
    out[20] = c->sys_gfa; out[21] = c->sys_map; out[22] = c->sys_reduce_g; out[23] = c->sys_reduce_m;
}

/* exact integer counters for the report */
void mg_counters(mg_ctx *c, uint64_t *out)
{
    out[0] = c->n_aligned; out[1] = c->n_multimapped; out[2] = c->n_lowconf; out[3] = c->n_skipped;
}
