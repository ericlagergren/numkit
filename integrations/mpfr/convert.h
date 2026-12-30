/* Exact interchange shared by the private and system-header adapters.
 * Include after the respective MPFR types and rounding constants. */
#ifndef NUMKIT_MPFR_CONVERT_H
#define NUMKIT_MPFR_CONVERT_H
#include <stdlib.h>
#include <string.h>
#include "numkit.h"

static numkit_decimal *parse(const char *s) { return numkit_decimal_parse(s, strlen(s)).value; }

static char *text(const numkit_decimal *x) {
    size_t n = numkit_decimal_format(x, NULL, 0);
    char *s = malloc(n + 1);
    if (!s || !n || numkit_decimal_format(x, s, n + 1) != n)
        abort();
    return s;
}

static numkit_decimal *integer(mpz_srcptr z) {
    char *s = malloc(mpz_sizeinbase(z, 10) + 2);
    if (!s)
        abort();
    numkit_decimal *v = parse(mpz_get_str(s, 10, z));
    free(s);
    return v;
}

/* Decode a finite nonzero magnitude n/d. Bound work before expanding an
 * exponent supplied by the input. Return a range direction if too large. */
static int ratio(mpz_ptr n, mpz_ptr d, const numkit_decimal *x) {
    char *s = text(x);
    char *digits = s + (*s == '-');
    char *e = strchr(digits, 'E');
    long scale = e ? strtol(e + 1, NULL, 10) : 0;
    if (e)
        *e = 0;
    char *dot = strchr(digits, '.');
    if (dot) {
        size_t places = strlen(dot + 1);
        scale -= (long)places;
        memmove(dot, dot + 1, places + 1);
    }
    long adjusted = scale + (long)strlen(digits) - 1;
    if (adjusted > 1000000 || adjusted < -1000000) {
        free(s);
        return adjusted > 0 ? 1 : -1;
    }
    if (mpz_set_str(n, digits, 10))
        abort();
    free(s);
    mpz_ui_pow_ui(d, 10, (unsigned long)labs(scale));
    if (scale > 0) {
        mpz_mul(n, n, d);
        mpz_set_ui(d, 1);
    }
    return 0;
}

/* Construct the exact decimal representation of (-1)^neg * m * 2^shift.
 * Remove factors of two before expanding the denominator into powers of 5. */
static numkit_decimal *dyadic(mpz_ptr m, long shift, int neg) {
    if (!mpz_sgn(m))
        return parse(neg ? "-0" : "0");
    long zeros = (long)mpz_scan1(m, 0);
    mpz_tdiv_q_2exp(m, m, zeros);
    shift += zeros;
    if (shift >= 0) {
        mpz_mul_2exp(m, m, shift);
        if (neg)
            mpz_neg(m, m);
        return integer(m);
    }
    mpz_t five;
    mpz_init(five);
    mpz_ui_pow_ui(five, 5, -shift);
    mpz_mul(m, m, five);
    mpz_clear(five);
    if (neg)
        mpz_neg(m, m);
    size_t size = mpz_sizeinbase(m, 10) + 32;
    char *s = malloc(size);
    if (!s)
        abort();
    mpz_get_str(s, 10, m);
    size_t len = strlen(s);
    snprintf(s + len, size - len, "E%ld", shift);
    numkit_decimal *v = parse(s);
    free(s);
    return v;
}

/* Round the magnitude to an integer. A prior ternary sign disambiguates
 * exact midpoints on the second rounding for an IEEE subnormal. */
static int quotient(mpz_ptr n, mpz_srcptr d, int neg, int mode, int prior) {
    mpz_t rest;
    mpz_init(rest);
    mpz_tdiv_qr(n, rest, n, d);
    int result = prior;
    if (mpz_sgn(rest)) {
        mpz_mul_2exp(rest, rest, 1);
        int half = mpz_cmp(rest, d);
        if (!half && prior)
            half = neg ? prior : -prior;
        int up = mode == MPFR_RNDN ? half > 0 || (!half && mpz_odd_p(n))
                                   : mode == MPFR_RNDA || mode == (neg ? MPFR_RNDD : MPFR_RNDU);
        if (up)
            mpz_add_ui(n, n, 1);
        result = (up != neg) ? 1 : -1;
    }
    mpz_clear(rest);
    return result;
}

#endif
