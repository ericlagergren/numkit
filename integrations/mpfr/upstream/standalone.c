/* Private helpers needed by MPFR 4.2.1's test objects and libfrtests.a.
 * No MPFR implementation objects are linked into this experiment. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#define MPFR_USE_NO_MACRO
#include <mpfr.h>

void mpfr_assert_fail(const char *file, int line, const char *expr) {
    fprintf(stderr, "%s:%d: assertion failed: %s\n", file, line, expr);
    abort();
}

void mpfr_dump(mpfr_srcptr x) {
    mpfr_out_str(stdout, 2, 0, x, MPFR_RNDN);
    putchar('\n');
}

const char *mpfr_print_rnd_mode(mpfr_rnd_t mode) {
    switch (mode) {
    case MPFR_RNDN: return "MPFR_RNDN";
    case MPFR_RNDZ: return "MPFR_RNDZ";
    case MPFR_RNDU: return "MPFR_RNDU";
    case MPFR_RNDD: return "MPFR_RNDD";
    case MPFR_RNDA: return "MPFR_RNDA";
    case MPFR_RNDF: return "MPFR_RNDF";
    default: return "unknown";
    }
}

void mpfr_nexttoinf(mpfr_ptr x) {
    if (mpfr_signbit(x)) mpfr_nextbelow(x);
    else mpfr_nextabove(x);
}

void mpfr_nexttozero(mpfr_ptr x) {
    if (mpfr_signbit(x)) mpfr_nextabove(x);
    else mpfr_nextbelow(x);
}

/* Set the normalized significand to 0.100... or 0.111..., preserving sign.
 * These constructors must work outside the current exponent bounds. */
void mpfr_setmin(mpfr_ptr x, mpfr_exp_t e) {
    size_t n = (x->_mpfr_prec + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS;
    memset(x->_mpfr_d, 0, n * sizeof(mp_limb_t));
    x->_mpfr_d[n - 1] = (mp_limb_t)1 << (GMP_NUMB_BITS - 1);
    x->_mpfr_exp = e;
}

void mpfr_setmax(mpfr_ptr x, mpfr_exp_t e) {
    size_t n = (x->_mpfr_prec + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS;
    memset(x->_mpfr_d, 0xff, n * sizeof(mp_limb_t));
    x->_mpfr_d[0] <<= n * GMP_NUMB_BITS - x->_mpfr_prec;
    x->_mpfr_exp = e;
}

void mpfr_set_str_binary(mpfr_ptr x, const char *s) {
    char *end;
    if (mpfr_strtofr(x, s, &end, 2, MPFR_RNDZ) != 0 || end == s || *end)
        mpfr_assert_fail(__FILE__, __LINE__, "expected exact binary fixture");
}

void mpfr_mpz_init(mpz_ptr z) { mpz_init(z); }
void mpfr_mpz_clear(mpz_ptr z) { mpz_clear(z); }

void mpfr_rand_raw(mp_limb_t *out, gmp_randstate_t state, mpfr_prec_t bits) {
    size_t n = (bits + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS;
    mpz_t z;
    mpz_init(z);
    mpz_urandomb(z, state, bits);
    memset(out, 0, n * sizeof(mp_limb_t));
    mpz_export(out, NULL, -1, sizeof(mp_limb_t), 0, 0, z);
    mpz_clear(z);
}

/* The private version-specific entry points use the same operation on
 * a narrower set of inputs. All arithmetic still goes through the adapter. */
int mpfr_add1(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    __mpfr_struct rhs = *b;
    rhs._mpfr_sign = a->_mpfr_sign;
    return mpfr_add(x, a, &rhs, r);
}
int mpfr_const_pi_internal(mpfr_ptr x, mpfr_rnd_t r) {
    return mpfr_const_pi(x, r);
}
int mpfr_powerof2_raw(mpfr_srcptr x) { return mpfr_min_prec(x) == 1; }
int mpfr_cmpabs_ui(mpfr_srcptr x, unsigned long n) {
    __mpfr_struct a = *x;
    a._mpfr_sign = 1;
    return mpfr_cmp_ui(&a, n);
}
int mpfr_set_sj_2exp(mpfr_ptr x, intmax_t n, intmax_t e, mpfr_rnd_t r) {
    return mpfr_set_si_2exp(x, n, e, r);
}
int mpfr_set_uj_2exp(mpfr_ptr x, uintmax_t n, intmax_t e, mpfr_rnd_t r) {
    return mpfr_set_ui_2exp(x, n, e, r);
}

int mpfr_buildopt_decimal_p(void) { return 0; }
int mpfr_buildopt_float128_p(void) { return 0; }
int mpfr_buildopt_gmpinternals_p(void) { return 0; }
int mpfr_buildopt_sharedcache_p(void) { return 0; }
const char *mpfr_buildopt_tune_case(void) { return "numkit"; }

int mpfr_total_order_p(mpfr_srcptr x, mpfr_srcptr y) {
    int neg = mpfr_signbit(x);
    if (neg != mpfr_signbit(y)) return neg;
    if (mpfr_nan_p(x)) return neg || mpfr_nan_p(y);
    if (mpfr_nan_p(y)) return !neg;
    return mpfr_cmp(x, y) <= 0;
}

/* Compare the high bits, treating missing low limbs as zeros. */
int mpfr_eq(mpfr_srcptr x, mpfr_srcptr y, unsigned long bits) {
    if (!mpfr_regular_p(x) || !mpfr_regular_p(y)) return mpfr_equal_p(x, y);
    if (x->_mpfr_sign != y->_mpfr_sign || x->_mpfr_exp != y->_mpfr_exp) return 0;
    size_t a = (x->_mpfr_prec + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS;
    size_t b = (y->_mpfr_prec + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS;
    while (bits && (a || b)) {
        mp_limb_t u = a ? x->_mpfr_d[--a] : 0;
        mp_limb_t v = b ? y->_mpfr_d[--b] : 0;
        if (bits < GMP_NUMB_BITS) return !((u ^ v) >> (GMP_NUMB_BITS - bits));
        if (u != v) return 0;
        bits -= GMP_NUMB_BITS;
    }
    return 1;
}

double mpfr_get_d1(mpfr_srcptr x) {
    return mpfr_get_d(x, mpfr_get_default_rounding_mode());
}

/* Round the normalized significand, then fold any carry into the scale. */
#define SPLIT(type, suffix) \
    type mpfr_get_##suffix##_2exp(long *e, mpfr_srcptr x, mpfr_rnd_t r) { \
        __mpfr_struct a = *x; \
        *e = 0; \
        if (mpfr_regular_p(x)) { *e = a._mpfr_exp; a._mpfr_exp = 0; } \
        type v = mpfr_get_##suffix(&a, r); \
        if (v == 1 || v == -1) { ++*e; v /= 2; } \
        return v; \
    }
SPLIT(double, d)
SPLIT(long double, ld)
