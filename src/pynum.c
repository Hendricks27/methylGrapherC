/*
 * pynum.c -- numbers the way Python computes and prints them (see pynum.h).
 *
 * Everything here relies on plain IEEE double arithmetic, one operation at a time: build
 * without -ffast-math and with -ffp-contract=off.
 */
#define _GNU_SOURCE
#include "pynum.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "util.h"

#ifdef __FAST_MATH__
#error "pynum.c must not be compiled with -ffast-math"
#endif

/* ------------------------------------------------------------------------- */
/* str(float)                                                                 */
/* ------------------------------------------------------------------------- */

/*
 * Python prints the shortest decimal string that reads back as the same double, and among
 * several of that length the one closest to the true value (David Gay's algorithm, mode 0).
 *
 * The same string is found here with the C library, whose printf and strtod round correctly:
 * for a number of digits p, the candidates are the two p-digit decimals on either side of the
 * value. printf gives the nearer one. If that one reads back as the value it is the answer for
 * this p; if not, the one on the other side may still read back (this happens next to a power of
 * two, where the doubles below are packed twice as densely as those above).
 */

static const uint64_t POW10[19] = {
    1ull, 10ull, 100ull, 1000ull, 10000ull, 100000ull, 1000000ull, 10000000ull, 100000000ull,
    1000000000ull, 10000000000ull, 100000000000ull, 1000000000000ull, 10000000000000ull,
    100000000000000ull, 1000000000000000ull, 10000000000000000ull, 100000000000000000ull,
    1000000000000000000ull};

/*
 * A p-digit decimal that reads back as a (a > 0 and finite), if there is one: its digits as a
 * number below 10^p and the decimal exponent of its first digit. Returns 1 if found.
 */
static int decimal_with_digits(double a, int p, uint64_t *mantissa, int *exp10)
{
    char buf[48];
    snprintf(buf, sizeof buf, "%.*e", p - 1, a);
    uint64_t m = 0;
    const char *s = buf;
    for (; *s != 'e'; s++)
        if (*s != '.') m = m * 10 + (uint64_t)(*s - '0');
    int e = atoi(s + 1);
    const double back = strtod(buf, NULL);
    if (back != a) {
        /* the nearest p-digit decimal lies beyond the halfway point to the next double;
           try its neighbour on the other side of a */
        if (back > a) {
            if (m == POW10[p - 1]) { m = POW10[p] - 1; e -= 1; } else m -= 1;
        } else {
            m += 1;
            if (m == POW10[p]) { m = POW10[p - 1]; e += 1; }
        }
        snprintf(buf, sizeof buf, "%llue%d", (unsigned long long)m, e - (p - 1));
        if (strtod(buf, NULL) != a) return 0;
    }
    *mantissa = m;
    *exp10 = e;
    return 1;
}

/* Digits (without trailing zeros) and decimal exponent of the first digit of the shortest decimal for a. */
static int shortest_decimal(double a, char *digits, int *exp10)
{
    uint64_t m = 0, tm;
    int e = 0, te, p;
    /* If p digits can do it, so can p + 1: look for the smallest p by bisection. Seventeen
       always can. Most values need 16 or 17, so those are tried first. */
    int lo, hi;
    if (decimal_with_digits(a, 15, &tm, &te)) {
        m = tm; e = te; p = 15;
        lo = 1; hi = 14;
    } else if (decimal_with_digits(a, 16, &tm, &te)) {
        m = tm; e = te; p = 16;
        lo = hi = 16;
    } else {
        if (!decimal_with_digits(a, 17, &tm, &te)) die("internal error: 17 digits do not reproduce a double");
        m = tm; e = te; p = 17;
        lo = hi = 17;
    }
    while (lo <= hi && hi < p) {
        const int mid = (lo + hi) / 2;
        if (decimal_with_digits(a, mid, &tm, &te)) {
            m = tm; e = te; p = mid;
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    int n = p;
    while (n > 1 && m % 10 == 0) { m /= 10; n--; }
    for (int i = n - 1; i >= 0; i--) { digits[i] = (char)('0' + m % 10); m /= 10; }
    *exp10 = e;
    return n;
}

int py_float_repr(double x, char *buf)
{
    char *w = buf;
    if (x != x) { memcpy(buf, "nan", 4); return 3; }
    if (signbit(x)) { *w++ = '-'; x = -x; }
    if (isinf(x)) { memcpy(w, "inf", 4); return (int)(w - buf) + 3; }
    if (x == 0.0) { memcpy(w, "0.0", 4); return (int)(w - buf) + 3; }

    char d[24];
    int exp10;
    const int nd = shortest_decimal(x, d, &exp10);
    const int decpt = exp10 + 1; /* the value is 0.d1d2... * 10^decpt */
    if (decpt <= -4 || decpt > 16) {
        *w++ = d[0];
        if (nd > 1) {
            *w++ = '.';
            memcpy(w, d + 1, (size_t)nd - 1);
            w += nd - 1;
        }
        w += sprintf(w, "e%c%02d", exp10 < 0 ? '-' : '+', exp10 < 0 ? -exp10 : exp10);
    } else if (decpt <= 0) {
        *w++ = '0';
        *w++ = '.';
        for (int i = 0; i < -decpt; i++) *w++ = '0';
        memcpy(w, d, (size_t)nd);
        w += nd;
    } else if (decpt >= nd) {
        memcpy(w, d, (size_t)nd);
        w += nd;
        for (int i = nd; i < decpt; i++) *w++ = '0';
        *w++ = '.';
        *w++ = '0';
    } else {
        memcpy(w, d, (size_t)decpt);
        w += decpt;
        *w++ = '.';
        memcpy(w, d + decpt, (size_t)(nd - decpt));
        w += nd - decpt;
    }
    *w = 0;
    return (int)(w - buf);
}

/* ------------------------------------------------------------------------- */
/* sum()                                                                      */
/* ------------------------------------------------------------------------- */

double py_sum3(double a, double b, double c, int compensated)
{
    /* sum() starts from the integer 0; adding the first float to it gives that float */
    double total = 0.0 + a;
    if (!compensated) {
        total += b;
        total += c;
        return total;
    }
    /* CPython 3.12 and later: Neumaier's variant of Kahan summation, as in builtin sum() */
    double comp = 0.0;
    const double items[2] = {b, c};
    for (int i = 0; i < 2; i++) {
        const double x = items[i];
        const double t = total + x;
        if (fabs(total) >= fabs(x)) comp += (total - t) + x;
        else comp += (x - t) + total;
        total = t;
    }
    if (comp != 0.0 && isfinite(comp)) total += comp;
    return total;
}

/* ------------------------------------------------------------------------- */
/* heterozygous_prob()                                                        */
/* ------------------------------------------------------------------------- */

/*
 * def heterozygous_prob(n, k):
 *     if k > n - k:
 *         k = n - k
 *     result = 1
 *     for i in range(1, k + 1):
 *         result = result * (n - i + 1) // i        # the binomial coefficient, exactly
 *     for d in range(n):
 *         if result % 2 == 0 or result > 1e40:
 *             result = result // 2
 *         else:
 *             result = result / 2
 *     return result
 *
 * The first loop needs integers of any size. In the second loop the value stays an integer
 * (halved with the remainder dropped) until it is odd and at most 1e40; that division makes it
 * a float, and from then on every step halves the float: "x // 2" is only taken for floats
 * that are even whole numbers, where it equals x / 2.
 */

typedef struct {
    uint32_t *d; /* little-endian limbs, no leading zero limb except for the value 0 */
    size_t n, cap;
} bigint;

static void big_push(bigint *b, uint32_t limb)
{
    if (b->n == b->cap) {
        b->cap = b->cap ? b->cap * 2 : 16;
        b->d = xrealloc(b->d, b->cap * sizeof(uint32_t));
    }
    b->d[b->n++] = limb;
}

static void big_mul_small(bigint *b, uint32_t m)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < b->n; i++) {
        const uint64_t cur = (uint64_t)b->d[i] * m + carry;
        b->d[i] = (uint32_t)cur;
        carry = cur >> 32;
    }
    if (carry) big_push(b, (uint32_t)carry);
}

/* floor division by a small number */
static void big_div_small(bigint *b, uint32_t v)
{
    uint64_t rem = 0;
    for (size_t i = b->n; i-- > 0;) {
        const uint64_t cur = (rem << 32) | b->d[i];
        b->d[i] = (uint32_t)(cur / v);
        rem = cur % v;
    }
    while (b->n > 1 && b->d[b->n - 1] == 0) b->n--;
}

static void big_halve(bigint *b)
{
    uint32_t carry = 0;
    for (size_t i = b->n; i-- > 0;) {
        const uint32_t cur = b->d[i];
        b->d[i] = (cur >> 1) | (carry << 31);
        carry = cur & 1;
    }
    while (b->n > 1 && b->d[b->n - 1] == 0) b->n--;
}

static size_t big_bits(const bigint *b)
{
    const uint32_t top = b->d[b->n - 1];
    if (top == 0) return 0;
    return (b->n - 1) * 32 + (size_t)(32 - __builtin_clz(top));
}

/* bit i of the value */
static int big_bit(const bigint *b, size_t i)
{
    return i / 32 < b->n ? (int)((b->d[i / 32] >> (i % 32)) & 1) : 0;
}

/* 64 bits of the value starting at bit `from` */
static uint64_t big_window(const bigint *b, size_t from)
{
    uint64_t v = 0;
    for (int k = 63; k >= 0; k--) v = (v << 1) | (uint64_t)big_bit(b, from + (size_t)k);
    return v;
}

/* whether any bit below bit `below` is set */
static int big_low_bits(const bigint *b, size_t below)
{
    for (size_t i = 0; i * 32 < below && i < b->n; i++) {
        uint32_t limb = b->d[i];
        if ((i + 1) * 32 > below) limb &= (uint32_t)((1u << (below - i * 32)) - 1);
        if (limb) return 1;
    }
    return 0;
}

/* result > 1e40, an exact comparison of an integer with that float (as Python does it) */
static int big_exceeds_1e40(const bigint *b)
{
    /* The double written 1e40 is a 53-bit number times 2^80. */
    static const double limit = 1e40;
    const uint64_t mantissa = (uint64_t)ldexp(limit, -80);
    const size_t bits = big_bits(b);
    if (bits != 133) return bits > 133;
    const uint64_t top = big_window(b, 80);
    if (top != mantissa) return top > mantissa;
    return big_low_bits(b, 80);
}

/* The integer as a double, rounded to nearest (ties to even). */
static double big_to_double(const bigint *b)
{
    const size_t bits = big_bits(b);
    if (bits <= 64) return (double)big_window(b, 0);
    const size_t shift = bits - 64;
    const uint64_t top = big_window(b, shift); /* the leading 64 bits */
    uint64_t m = top >> 11;                    /* 53 of them */
    const uint64_t rest = top & 0x7FF;
    const int sticky = big_low_bits(b, shift);
    if (rest > 0x400 || (rest == 0x400 && (sticky || (m & 1)))) m++;
    return ldexp((double)m, (int)(shift + 11));
}

double py_heterozygous_prob(uint64_t n, uint64_t k)
{
    if (k > n || n > 0xFFFFFFFFull) die("internal error: heterozygous_prob(%llu, %llu)", (unsigned long long)n, (unsigned long long)k);
    if (k > n - k) k = n - k;
    bigint r = {NULL, 0, 0};
    big_push(&r, 1);
    for (uint64_t i = 1; i <= k; i++) {
        big_mul_small(&r, (uint32_t)(n - i + 1));
        big_div_small(&r, (uint32_t)i);
    }

    int is_float = 0;
    double x = 0.0;
    for (uint64_t d = 0; d < n; d++) {
        if (!is_float) {
            if ((r.d[0] & 1) == 0 || big_exceeds_1e40(&r)) {
                big_halve(&r);
            } else {
                x = big_to_double(&r) / 2.0; /* int / 2, correctly rounded: halving a double is exact */
                is_float = 1;
            }
        } else {
            x = x / 2.0;
            if (x == 0.0) break; /* and there it stays */
        }
    }
    if (!is_float) x = big_to_double(&r); /* still an integer (only for n == 0, where it is 1) */
    free(r.d);
    return x;
}

/* ------------------------------------------------------------------------- */
/* phred_to_prob, int()                                                       */
/* ------------------------------------------------------------------------- */

void py_phred_table(double out[128])
{
    /* Python evaluates 10 ** x with the C library's pow() at run time. volatile keeps the
       compiler from working the values out itself, which could round differently. */
    volatile double ten = 10.0;
    for (int q = 0; q < 128; q++) out[q] = 0.0;
    for (int q = 33; q < 127; q++) {
        volatile double exponent = -((double)(q - 33) / 10.0);
        out[q] = pow(ten, exponent);
    }
}

/*
 * int() refuses a text of more than 4300 digits since CPython 3.11, and in the later releases of
 * the older series: from 3.10.7, 3.9.14, 3.8.14 and 3.7.14 on.
 */
static int int_digit_limit = 4300;

void py_int_set_python(int major, int minor, int micro)
{
    int limited = 1;
    if (major == 3 && minor < 11 && micro >= 0) {
        if (minor == 10) limited = micro >= 7;
        else if (minor >= 7) limited = micro >= 14;
        else limited = 0;
    } else if (major == 3 && minor < 7) {
        limited = 0;
    }
    int_digit_limit = limited ? 4300 : 0;
}

int py_int_digit_limit(void)
{
    return int_digit_limit;
}

/* The blanks int() skips around an ASCII number: those of C's isspace(), not the larger set of str.strip(). */
static int int_space(char c)
{
    return c == ' ' || (c >= '\t' && c <= '\r');
}

int py_parse_int(const char *s, size_t n, int64_t *out)
{
    size_t a = 0, b = n;
    while (a < b && int_space(s[a])) a++;
    while (b > a && int_space(s[b - 1])) b--;
    int negative = 0;
    if (a < b && (s[a] == '+' || s[a] == '-')) { negative = s[a] == '-'; a++; }
    if (a == b) return PY_INT_INVALID;
    uint64_t value = 0;
    size_t significant = 0, digits = 0;
    int last_was_digit = 0;
    for (size_t i = a; i < b; i++) {
        const char ch = s[i];
        if (ch == '_') {
            if (!last_was_digit) return PY_INT_INVALID; /* leading or doubled underscore */
            last_was_digit = 0;
            continue;
        }
        if (ch < '0' || ch > '9') return PY_INT_INVALID;
        last_was_digit = 1;
        digits++;
        if (significant || ch != '0') {
            significant++;
            if (significant <= 18) value = value * 10 + (uint64_t)(ch - '0');
        }
    }
    if (!last_was_digit) return PY_INT_INVALID; /* trailing underscore */
    /* leading zeros are digits of the limit as well */
    if (int_digit_limit && digits > (size_t)int_digit_limit) return PY_INT_INVALID;
    if (significant > 18) { *out = negative ? -1 : 1; return PY_INT_HUGE; }
    *out = negative ? -(int64_t)value : (int64_t)value;
    return PY_INT_OK;
}
