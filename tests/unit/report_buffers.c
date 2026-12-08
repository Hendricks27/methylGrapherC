/*
 * report_buffers.c -- a test of src/pyout.c against real Python interpreters.
 *
 *     report_buffers <major> <minor> <micro> <file> < probe.out
 *
 * probe.out is what report_buffers.py printed with a Python of that version: lines
 * "<multi> <length> ... | <size> ...", the lengths of the texts given to write() one after the
 * other and the size of the file after each of them and after close(). The same writes are
 * done here with the file object of pyout.c, and the lines are printed with the sizes that
 * come out of it: the test passes if the output equals the input. <file> has to be in the
 * directory (or at least on the file system) in which the probe was made, because the block
 * size of the file system decides about the size of one of the buffers. <micro> -1 stands for
 * the last releases of <major>.<minor>. report_buffers.sh does all of this.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "pyout.h"

static long long size_of(const char *path)
{
    struct stat st;
    if (stat(path, &st) != 0) {
        perror(path);
        exit(2);
    }
    return (long long)st.st_size;
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fprintf(stderr, "usage: report_buffers <major> <minor> <micro> <file> < probe.out\n");
        return 2;
    }
    ptf_set_python(atoi(argv[1]), atoi(argv[2]), atoi(argv[3]));
    const char *path = argv[4];
    size_t cap = 1 << 16, line_cap = 1 << 16;
    char *text = malloc(cap), *line = malloc(line_cap);
    if (!text || !line) return 2;
    while (fgets(line, (int)line_cap, stdin)) {
        char *bar = strchr(line, '|');
        if (!bar || !strchr(line, '\n')) {
            fprintf(stderr, "a line that is too long or has no '|'\n");
            return 2;
        }
        *bar = '\0';
        char *p = line;
        const long multi = strtol(p, &p, 10);
        printf("%ld", multi);
        py_text_file *f = ptf_open(path);
        char sizes[1 << 12];
        size_t used = 0;
        for (;;) {
            char *end;
            const long given = strtol(p, &end, 10);
            if (end == p) break;
            p = end;
            if (given < 0) {
                fprintf(stderr, "a negative length\n");
                return 2;
            }
            const size_t n = (size_t)given;
            if (n > cap) {
                cap = n * 2;
                text = realloc(text, cap);
                if (!text) return 2;
            }
            memset(text, 'x', n);
            ptf_write(f, text, n);
            printf(" %ld", given);
            used += (size_t)snprintf(sizes + used, sizeof sizes - used, " %lld", size_of(path));
            if (used >= sizeof sizes - 32) return 2;
        }
        ptf_close(f);
        printf(" |%s %lld\n", sizes, size_of(path));
    }
    return 0;
}
