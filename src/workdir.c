/*
 * workdir.c -- files around a MethylCall run: input and result files, left-over temporary files.
 */
#define _GNU_SOURCE
#include "workdir.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <libgen.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "kernel.h"
#include "pynum.h"
#include "util.h"

/* ------------------------------------------------------------------------- */
/* left-over temporary files of the Python program                            */
/* ------------------------------------------------------------------------- */

static void list_add(name_list *l, size_t *cap, const char *name)
{
    if (l->count == *cap) {
        *cap = *cap ? *cap * 2 : 64;
        l->name = xrealloc(l->name, *cap * sizeof(char *));
    }
    l->name[l->count++] = xstrdup(name);
}

static int by_name(const void *a, const void *b)
{
    return strcmp(*(char *const *)a, *(char *const *)b);
}

/* A number as str(int) writes it, below `limit`; returns its end or NULL. */
static const char *small_number(const char *s, long long limit)
{
    if (*s < '0' || *s > '9') return NULL;
    if (*s == '0') return s + 1;
    long long v = 0;
    while (*s >= '0' && *s <= '9') {
        v = v * 10 + (*s - '0');
        if (v >= limit) return NULL;
        s++;
    }
    return s;
}

/*
 * Whether `name`, without regard to case, is mcall.<worker>.<split>.tmp or gcall.<worker>.<split>.tmp
 * for a worker below `threads` and a split below 100; `canonical` gets it in lower case.
 */
static int temporary_name(const char *name, long long threads, char *canonical, size_t cap)
{
    const size_t n = strlen(name);
    if (n >= cap) return 0;
    for (size_t i = 0; i <= n; i++) canonical[i] = (char)((name[i] >= 'A' && name[i] <= 'Z') ? name[i] + 32 : name[i]);
    if (strncmp(canonical, "mcall.", 6) != 0 && strncmp(canonical, "gcall.", 6) != 0) return 0;
    const char *p = small_number(canonical + 6, threads);
    if (!p || *p != '.') return 0;
    p = small_number(p + 1, 100);
    return p && strcmp(p, ".tmp") == 0;
}

static name_list leftovers_in(const char *work_dir, long long threads)
{
    name_list found = {NULL, 0};
    size_t cap = 0;
    struct stat st;
    char canonical[64];
    char *dir_path = xasprintf("%s/", work_dir);
    DIR *dir = opendir(dir_path);
    if (dir) {
        /* Entries are matched without regard to case and then asked for by the exact name: on a
           file system that ignores case, open() in the Python program finds such a file too. */
        for (;;) {
            errno = 0;
            const struct dirent *entry = readdir(dir);
            if (!entry) {
                if (errno != 0) die("cannot list %s: %s", work_dir, strerror(errno));
                break;
            }
            if (temporary_name(entry->d_name, threads, canonical, sizeof canonical)) list_add(&found, &cap, canonical);
        }
        closedir(dir);
    } else {
        /* the directory cannot be listed: ask for every name */
        for (int kind = 0; kind < 2; kind++)
            for (long long pid = 0; pid < threads; pid++)
                for (int split = 0; split < 100; split++) {
                    snprintf(canonical, sizeof canonical, "%s.%lld.%d.tmp", kind ? "gcall" : "mcall", pid, split);
                    list_add(&found, &cap, canonical);
                }
    }
    free(dir_path);
    if (found.count) qsort(found.name, found.count, sizeof(char *), by_name);
    name_list present = {NULL, 0};
    cap = 0;
    for (size_t i = 0; i < found.count; i++) {
        if (i == 0 || strcmp(found.name[i], found.name[i - 1]) != 0) {
            char *path = xasprintf("%s/%s", work_dir, found.name[i]);
            if (lstat(path, &st) == 0) list_add(&present, &cap, found.name[i]);
            free(path);
        }
    }
    for (size_t i = 0; i < found.count; i++) free(found.name[i]);
    free(found.name);
    return present;
}

name_list workdir_check(const char *const *inputs, const char *const *outputs, const char *work_dir,
                        int genotyping, long long threads)
{
    struct stat st;
    for (int pass = 0; pass < 2; pass++)
        for (const char *const *p = pass ? outputs : inputs; *p; p++)
            if (stat(*p, &st) == 0 && !S_ISREG(st.st_mode)) unsupported("%s is not a regular file", *p);

    name_list leftovers = leftovers_in(work_dir, threads);
    for (size_t i = 0; i < leftovers.count; i++) {
        char *path = xasprintf("%s/%s", work_dir, leftovers.name[i]);
        if (leftovers.name[i][0] == 'g' && !genotyping)
            unsupported("%s was left behind by an earlier run, and without genotyping the Python MethylCall would read it "
                        "into its result; remove the gcall.*.tmp files", path);
        /* The others are overwritten and later deleted by the Python program. Deleting the file
           comes to the same thing only for an ordinary file under this one name that may be written to. */
        if (lstat(path, &st) != 0) die("cannot examine %s: %s", path, strerror(errno));
        if (!S_ISREG(st.st_mode) || st.st_nlink != 1 || access(path, W_OK) != 0)
            unsupported("%s is in the way of the temporary files of the Python MethylCall and is not an ordinary "
                        "writable file", path);
        free(path);
    }
    return leftovers;
}

void workdir_probe(const char *work_dir)
{
    char *probe = xasprintf("%s/" PROGRAM_NAME ".XXXXXX.probe", work_dir);
    const int fd = mkstemps(probe, 6);
    if (fd < 0) unsupported("cannot create files in %s (%s)", work_dir, strerror(errno));
    close(fd);
    if (unlink(probe) != 0) unsupported("cannot delete files in %s (%s)", work_dir, strerror(errno));
    free(probe);
}

void workdir_remove_leftovers(const char *work_dir, name_list *leftovers)
{
    for (size_t i = 0; i < leftovers->count; i++) {
        char *path = xasprintf("%s/%s", work_dir, leftovers->name[i]);
        if (unlink(path) != 0) die("cannot delete %s, left behind by an earlier run: %s", path, strerror(errno));
        free(path);
        free(leftovers->name[i]);
    }
    if (leftovers->count)
        logmsg("removed %zu temporary files that an interrupted run of the Python MethylCall had left behind", leftovers->count);
    free(leftovers->name);
    leftovers->name = NULL;
    leftovers->count = 0;
}
