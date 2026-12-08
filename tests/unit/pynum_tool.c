/*
 * pynum_tool.c -- makes the Python-compatible arithmetic of pynum.c available on the command
 * line, so that check_pynum.py can compare it with Python itself.
 *
 *   pynum_tool repr            doubles as 16 hex digits on stdin, one per line -> str(x) per line
 *   pynum_tool ratios <max>    str(m / c) for c = 1..max, m = 0..c
 *   pynum_tool sum <0|1>       three doubles (hex) per line -> their sum (hex); 1 = compensated
 *   pynum_tool het             "n k" per line -> heterozygous_prob(n, k) (hex)
 *   pynum_tool phred           the 94 error probabilities for the quality characters 33..126 (hex)
 *   pynum_tool int [X.Y.Z]     one text per line -> "ok <value>", "huge <sign>" or "invalid";
 *                              the Python release whose limit of digits is followed (as -python_version)
 */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "pynum.h"

static double from_bits(uint64_t bits)
{
    double x;
    memcpy(&x, &bits, 8);
    return x;
}

static uint64_t to_bits(double x)
{
    uint64_t bits;
    memcpy(&bits, &x, 8);
    return bits;
}

int main(int argc, char **argv)
{
    if (argc < 2) return 2;
    char buf[PY_FLOAT_REPR_MAX];
    char line[65536];
    static char out_buffer[1 << 20];
    setvbuf(stdout, out_buffer, _IOFBF, sizeof out_buffer);

    if (strcmp(argv[1], "repr") == 0) {
        uint64_t bits;
        while (scanf("%" SCNx64, &bits) == 1) {
            py_float_repr(from_bits(bits), buf);
            puts(buf);
        }
    } else if (strcmp(argv[1], "ratios") == 0 && argc > 2) {
        const unsigned long max = strtoul(argv[2], NULL, 10);
        for (unsigned long c = 1; c <= max; c++)
            for (unsigned long m = 0; m <= c; m++) {
                py_float_repr((double)m / (double)c, buf);
                puts(buf);
            }
    } else if (strcmp(argv[1], "sum") == 0 && argc > 2) {
        const int compensated = atoi(argv[2]);
        uint64_t a, b, c;
        while (scanf("%" SCNx64 " %" SCNx64 " %" SCNx64, &a, &b, &c) == 3)
            printf("%016" PRIx64 "\n", to_bits(py_sum3(from_bits(a), from_bits(b), from_bits(c), compensated)));
    } else if (strcmp(argv[1], "het") == 0) {
        uint64_t n, k;
        while (scanf("%" SCNu64 " %" SCNu64, &n, &k) == 2)
            printf("%016" PRIx64 "\n", to_bits(py_heterozygous_prob(n, k)));
    } else if (strcmp(argv[1], "phred") == 0) {
        double table[128];
        py_phred_table(table);
        for (int q = 33; q < 127; q++) printf("%016" PRIx64 "\n", to_bits(table[q]));
    } else if (strcmp(argv[1], "int") == 0) {
        if (argc > 2) {
            int major = 3, minor = 12, micro = -1;
            if (sscanf(argv[2], "%d.%d.%d", &major, &minor, &micro) < 2) return 2;
            py_int_set_python(major, minor, micro);
        }
        while (fgets(line, sizeof line, stdin)) {
            size_t n = strlen(line);
            if (n && line[n - 1] == '\n') n--;
            int64_t v;
            const int rc = py_parse_int(line, n, &v);
            if (rc == PY_INT_OK) printf("ok %" PRId64 "\n", v);
            else if (rc == PY_INT_HUGE) printf("huge %" PRId64 "\n", v);
            else puts("invalid");
        }
    } else {
        return 2;
    }
    return 0;
}
