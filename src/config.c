/*
 * config.c -- config.ini as main.py reads it (utility.ConfigParser).
 */
#define _GNU_SOURCE
#include "config.h"

#include <libgen.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "pynum.h"
#include "util.h"

/* The entries of [default] that main.py asks for. */
enum { KEY_VG_PATH = 0, KEY_THREAD = 1, KEY_COUNT = 2, KEY_OTHER = 2 };

typedef struct {
    int present;                /* the block has the key ... */
    const unsigned char *value; /* ... with this value (NULL: None) */
    size_t len;
} entry;

static int key_kind(const unsigned char *key, size_t n)
{
    if (n == 7 && memcmp(key, "vg_path", 7) == 0) return KEY_VG_PATH;
    if (n == 6 && memcmp(key, "thread", 6) == 0) return KEY_THREAD;
    return KEY_OTHER;
}

/*
 * ConfigParser.parse() on the file at `path`, then what main.py does with the result:
 *
 *     vg_path = "vg"; thread = 1
 *     try:
 *         config = utility.ConfigParser("config.ini")
 *         vg_path = config.get("default", "vg_path")
 *         thread = config.get("default", "thread")
 *     except: pass
 *     try: thread = int(thread)
 *     except: thread = 1
 *
 * Anything the parser trips over (no file, text that does not decode, a line with two "=",
 * an entry before the first [section]) leaves both defaults. A file that is read without an
 * entry leaves None.
 */
static config_values values_from(const char *path)
{
    config_values result = {xstrdup("vg"), 0, NULL, 0, 1, NULL};

    FILE *fh = fopen(path, "rb");
    if (!fh) return result;
    size_t cap = 1 << 16, len = 0;
    unsigned char *buf = xmalloc(cap);
    for (;;) {
        if (len == cap) { cap *= 2; buf = xrealloc(buf, cap); }
        const size_t got = fread(buf + len, 1, cap - len, fh);
        if (got == 0) break;
        len += got;
    }
    const int failed = ferror(fh);
    fclose(fh);
    if (failed || !utf8_valid(buf, len)) goto out; /* reading in text mode raises */

    {
        int in_block = 0;      /* a [section] line has been seen */
        int in_default = 0;    /* and the current one is [default] */
        entry e[KEY_COUNT] = {{0, NULL, 0}, {0, NULL, 0}};
        int last_key = KEY_OTHER; /* the key of the last "key = value" line, in any section */

        size_t at = 0;
        while (at < len) {
            /* a line of text mode: ended by "\n", "\r\n" or "\r" */
            size_t end = at;
            while (end < len && buf[end] != '\n' && buf[end] != '\r') end++;
            const unsigned char *line = buf + at;
            size_t n = end - at;
            at = end + 1;
            py_strip(&line, &n);
            if (n == 0 || line[0] == '#') continue;
            if (line[0] == '[') {
                /* block_name = line[1:-1]: without the first and the last character */
                size_t last = n;
                do last--; while (last > 0 && (line[last] & 0xC0) == 0x80);
                const size_t name_len = last >= 1 ? last - 1 : 0;
                in_block = 1;
                in_default = name_len == 7 && memcmp(line + 1, "default", 7) == 0;
                if (in_default) /* self._data[block_name] = {} */
                    for (int k = 0; k < KEY_COUNT; k++) e[k].present = 0;
                continue;
            }
            const unsigned char *eq = memchr(line, '=', n);
            if (eq) {
                if (memchr(eq + 1, '=', (size_t)(line + n - eq - 1))) goto out; /* too many values to unpack */
                if (!in_block) goto out;                                         /* KeyError: '' */
                const unsigned char *key = line, *value = eq + 1;
                size_t key_len = (size_t)(eq - line), value_len = (size_t)(line + n - value);
                py_strip(&key, &key_len);
                py_strip(&value, &value_len);
                last_key = key_kind(key, key_len);
                if (in_default && last_key != KEY_OTHER) {
                    e[last_key].present = 1;
                    e[last_key].value = value;
                    e[last_key].len = value_len;
                }
            } else {
                if (!in_block) goto out; /* KeyError */
                /* self._data[block_name][key] = None, with the key of the last "key = value" line */
                if (in_default && last_key != KEY_OTHER) {
                    e[last_key].present = 1;
                    e[last_key].value = NULL;
                    e[last_key].len = 0;
                }
            }
        }

        /* The file was read: both variables are what get() returns. */
        free(result.vg_path);
        result.vg_path = NULL;
        if (e[KEY_VG_PATH].present && e[KEY_VG_PATH].value) {
            /* Python keeps such a string and fails when it is made part of a command */
            if (memchr(e[KEY_VG_PATH].value, 0, e[KEY_VG_PATH].len)) result.vg_path_has_nul = 1;
            result.vg_path = xmalloc(e[KEY_VG_PATH].len + 1);
            memcpy(result.vg_path, e[KEY_VG_PATH].value, e[KEY_VG_PATH].len);
            result.vg_path[e[KEY_VG_PATH].len] = 0;
        }
        if (e[KEY_THREAD].present && e[KEY_THREAD].value) {
            result.thread_len = e[KEY_THREAD].len;
            result.thread_text = xmalloc(result.thread_len + 1);
            memcpy(result.thread_text, e[KEY_THREAD].value, result.thread_len);
            result.thread_text[result.thread_len] = 0;
        }
    }
out:
    free(buf);
    return result;
}

void config_threads(config_values *c)
{
    c->threads = 1;
    c->threads_problem = NULL;
    if (!c->thread_text) return; /* int(None) raises: 1 */
    for (size_t i = 0; i < c->thread_len; i++)
        if ((unsigned char)c->thread_text[i] >= 0x80) {
            c->threads_problem = "the thread entry of config.ini has characters outside ASCII";
            return;
        }
    int64_t v;
    const int rc = py_parse_int(c->thread_text, c->thread_len, &v);
    if (rc == PY_INT_OK) {
        c->threads = v;
    } else if (rc == PY_INT_HUGE) {
        c->threads = v > 0 ? LLONG_MAX : LLONG_MIN;
        c->threads_problem = "the thread entry of config.ini is a number of more than 18 digits";
    }
}

config_values config_read(void)
{
    /*
     * utility.ConfigParser.find():
     *     for p in ["./", "~", os.path.dirname(__file__)]:
     *         path = os.path.join(p, self._path)
     *         if os.path.exists(path):
     *             self._path = path
     * The path found so far is what the next place is joined with. So a file beside the program
     * is used if it exists, unless a directory literally named "~" in the current directory has
     * one: then the last place looked at is "<program directory>/~/config.ini".
     */
    char exe[PATH_MAX];
    const ssize_t n = readlink("/proc/self/exe", exe, sizeof exe - 1);
    const char *places[3] = {"./", "~", NULL};
    if (n > 0) {
        exe[n] = 0;
        places[2] = dirname(exe);
    }
    char *path = xstrdup("config.ini");
    struct stat st;
    for (int i = 0; i < 3; i++) {
        if (!places[i]) continue;
        char *candidate = path_join(places[i], path);
        if (stat(candidate, &st) == 0) { free(path); path = candidate; }
        else free(candidate);
    }
    const config_values values = values_from(path);
    free(path);
    return values;
}
