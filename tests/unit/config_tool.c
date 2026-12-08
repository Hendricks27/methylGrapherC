/*
 * config_tool.c -- prints what config.c takes from config.ini, for check_files.py: the
 * default number of threads in the first line; in the second "None" where the Python program
 * has None as the vg executable, otherwise "=" and the bytes of the entry as hexadecimal digits.
 * Exit status 3 if the thread entry is one that is declined. An argument X.Y.Z is the Python
 * release whose int() is followed (as -python_version).
 */
#include <limits.h>
#include <stdio.h>

#include "config.h"
#include "pynum.h"
#include "util.h"

int main(int argc, char **argv)
{
    if (argc > 1) {
        int major = 3, minor = 12, micro = -1;
        if (sscanf(argv[1], "%d.%d.%d", &major, &minor, &micro) < 2) return 2;
        py_int_set_python(major, minor, micro);
    }
    config_values c = config_read();
    config_threads(&c);
    if (c.threads_problem && c.threads != LLONG_MAX && c.threads != LLONG_MIN) unsupported("%s", c.threads_problem);
    printf("%lld\n", c.threads);
    if (!c.vg_path) {
        puts("None");
    } else {
        putchar('=');
        for (const unsigned char *p = (const unsigned char *)c.vg_path; *p; p++) printf("%02x", *p);
        if (c.vg_path_has_nul) fputs(" NUL", stdout);
        putchar('\n');
    }
    return 0;
}
