/*
 * pynum.h -- numbers the way Python computes and prints them.
 *
 * methylGrapher's MethylCall is a Python program, and its result files carry numbers that Python
 * computed and printed: methylation levels, genotype likelihoods. To produce the same files, the
 * few places where "what Python does" is more specific than IEEE arithmetic are reproduced here.
 */
#ifndef MGCALL_PYNUM_H
#define MGCALL_PYNUM_H

#include <stddef.h>
#include <stdint.h>

/*
 * str(x) of a Python float: the shortest decimal that reads back as x, written with an exponent
 * below 1e-4 and from 1e16 on, and with ".0" after a whole number. Writes at most
 * PY_FLOAT_REPR_MAX bytes including the final NUL and returns the length without it.
 */
#define PY_FLOAT_REPR_MAX 32
int py_float_repr(double x, char *buf);

/*
 * sum([a, b, c]) for three Python floats. CPython 3.12 changed sum() to carry a correction term
 * (Neumaier's method); before that it added one after the other. The two can differ in the
 * last bit.
 */
double py_sum3(double a, double b, double c, int compensated);

/* mcall.heterozygous_prob(n, k), for 0 <= k <= n < 2^32. */
double py_heterozygous_prob(uint64_t n, uint64_t k);

/*
 * utility.phred_to_prob for the quality characters 33..126:
 * out[q] = 10 ** (-((q - 33) / 10.0)). The other entries are 0.
 */
void py_phred_table(double out[128]);

/*
 * int(text) for a decimal number in ASCII: blanks around it, a sign, digits, single underscores
 * between digits. Returns PY_INT_OK with *out set; PY_INT_HUGE for a valid number beyond 18
 * digits, with *out = 1 or -1 telling its sign; PY_INT_INVALID for anything else. (Python also
 * takes digits and blanks from other scripts; text outside ASCII is invalid here.)
 *
 * A number of more than 4300 digits is invalid, as in the Pythons that have this limit, which
 * is the default: py_int_set_python() tells which Python is followed (micro < 0: the last
 * release of the series). py_int_digit_limit() is 4300 then, and 0 for a Python without limit.
 */
enum { PY_INT_OK = 0, PY_INT_HUGE = 1, PY_INT_INVALID = -1 };
int py_parse_int(const char *s, size_t n, int64_t *out);
void py_int_set_python(int major, int minor, int micro);
int py_int_digit_limit(void);

#endif
