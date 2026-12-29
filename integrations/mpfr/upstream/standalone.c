/* Private helpers needed by MPFR 4.2.1's test objects and libfrtests.a.
 * No MPFR implementation objects are linked into this experiment. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#define MPFR_USE_NO_MACRO
#include "standalone-native.h"
#include <mpfr.h>

/* Tests compare directly against this private two-bit constant. */
static mp_limb_t one_limb = (mp_limb_t)1 << (GMP_NUMB_BITS - 1);
const mpfr_t __gmpfr_one = {{2, 1, 1, &one_limb}};

void mpfr_assert_fail(const char *file, int line, const char *expr) {
    fprintf(stderr, "%s:%d: assertion failed: %s\n", file, line, expr);
    abort();
}

/* Private diagnostics must expose raw bits, including invalid padding
 * or a missing high bit, without normalizing the value first. */
static void dump_bits(const mp_limb_t *m, mpfr_prec_t p, int separate, int padding) {
    long bits = (p + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS * GMP_NUMB_BITS;
    for (long i = bits - 1; i >= 0; --i) {
        if (i + 1 == bits - p) {
            if (!padding) return;
            putchar('[');
        }
        putchar('0' + ((m[i / GMP_NUMB_BITS] >> (i % GMP_NUMB_BITS)) & 1));
        if (separate && !(i % GMP_NUMB_BITS)) putchar('.');
    }
    if (padding && bits != p) putchar(']');
}

void mpfr_print_mant_binary(const char *label, const mp_limb_t *m, mpfr_prec_t p) {
    printf("%s ", label);
    dump_bits(m, p, 1, 1);
    putchar('\n');
}

void mpfr_dump(mpfr_srcptr x) {
    if (mpfr_signbit(x)) putchar('-');
    if (mpfr_nan_p(x)) puts("@NaN@");
    else if (mpfr_inf_p(x)) puts("@Inf@");
    else if (mpfr_zero_p(x)) puts("0");
    else {
        long p = x->_mpfr_prec;
        long last = (p - 1) / GMP_NUMB_BITS;
        int n = !(x->_mpfr_d[last] >> (GMP_NUMB_BITS - 1));
        unsigned pad = (GMP_NUMB_BITS - p % GMP_NUMB_BITS) % GMP_NUMB_BITS;
        int t = !!(x->_mpfr_d[0] & (((mp_limb_t)1 << pad) - 1));
        long e = x->_mpfr_exp;
        char range = e < mpfr_get_emin() ? '<' : e > mpfr_get_emax() ? '>' : 0;
        fputs("0.", stdout);
        dump_bits(x->_mpfr_d, p, 0, t);
        printf("E%ld", e);
        if (n || t || range) {
            fputs("!!!", stdout);
            if (n) putchar('N');
            if (t) putchar('T');
            if (range) putchar(range);
            fputs("!!!", stdout);
        }
        putchar('\n');
    }
}

const char *mpfr_print_rnd_mode(mpfr_rnd_t mode) {
    switch (mode) {
    case MPFR_RNDN: return "MPFR_RNDN";
    case MPFR_RNDZ: return "MPFR_RNDZ";
    case MPFR_RNDU: return "MPFR_RNDU";
    case MPFR_RNDD: return "MPFR_RNDD";
    case MPFR_RNDA: return "MPFR_RNDA";
    case MPFR_RNDF: return "MPFR_RNDF";
    default: return NULL;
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

int mpfr_buildopt_decimal_p(void) {
#ifdef MPFR_WANT_DECIMAL_FLOATS
    return 1;
#else
    return 0;
#endif
}
int mpfr_buildopt_float128_p(void) {
#ifdef MPFR_WANT_FLOAT128
    return 1;
#else
    return 0;
#endif
}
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

/* The custom interface borrows a caller-owned array of limbs. There is
 * no allocation header to initialize, and relocation only changes the
 * pointer since the caller moves the bytes. */
size_t mpfr_custom_get_size(mpfr_prec_t p) {
    return (1 + (p - 1) / GMP_NUMB_BITS) * sizeof(mp_limb_t);
}

void mpfr_custom_init(void *storage, mpfr_prec_t p) {
    if (!storage || (uintptr_t)storage % _Alignof(mp_limb_t) ||
        p < MPFR_PREC_MIN || p > MPFR_PREC_MAX)
        abort();
}

void mpfr_custom_move(mpfr_ptr x, void *storage) {
    x->_mpfr_d = storage;
}

void *mpfr_custom_get_significand(mpfr_srcptr x) {
    return x->_mpfr_d;
}

mpfr_exp_t mpfr_custom_get_exp(mpfr_srcptr x) {
    return x->_mpfr_exp;
}

void mpfr_custom_init_set(mpfr_ptr x, int kind, mpfr_exp_t e,
                          mpfr_prec_t p, void *storage) {
    x->_mpfr_prec = p;
    x->_mpfr_sign = kind < 0 ? -1 : 1;
    x->_mpfr_d = storage;
    switch (abs(kind)) {
    case MPFR_NAN_KIND: x->_mpfr_exp = __MPFR_EXP_NAN; break;
    case MPFR_INF_KIND: x->_mpfr_exp = __MPFR_EXP_INF; break;
    case MPFR_ZERO_KIND: x->_mpfr_exp = __MPFR_EXP_ZERO; break;
    case MPFR_REGULAR_KIND: x->_mpfr_exp = e; break;
    default: abort();
    }
}

int mpfr_custom_get_kind(mpfr_srcptr x) {
    if (mpfr_nan_p(x)) return MPFR_NAN_KIND;
    if (mpfr_inf_p(x)) return x->_mpfr_sign * MPFR_INF_KIND;
    if (mpfr_zero_p(x)) return x->_mpfr_sign * MPFR_ZERO_KIND;
    return x->_mpfr_sign * MPFR_REGULAR_KIND;
}
