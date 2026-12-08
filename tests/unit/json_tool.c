/*
 * json_tool.c -- prints what replacement.c makes of a node replacement table, for
 * check_files.py: one line "<from> <to>" per entry, "-" for a target that names no segment.
 * Exit status 3 if the file is declined. A second argument X.Y.Z is the Python release whose
 * limit of digits in a number is followed (as -python_version).
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

#include "pynum.h"
#include "replacement.h"

int main(int argc, char **argv)
{
    if (argc != 2 && argc != 3) return 2;
    if (argc == 3) {
        int major = 3, minor = 12, micro = -1;
        if (sscanf(argv[2], "%d.%d.%d", &major, &minor, &micro) < 2) return 2;
        py_int_set_python(major, minor, micro);
    }
    uint32_t *from, *to;
    uint64_t count;
    replacements_parse(argv[1], &from, &to, &count);
    for (uint64_t i = 0; i < count; i++) {
        if (to[i] == 0xFFFFFFFFu) printf("%" PRIu32 " -\n", from[i]);
        else printf("%" PRIu32 " %" PRIu32 "\n", from[i], to[i]);
    }
    free(from);
    free(to);
    return 0;
}
