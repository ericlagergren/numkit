/* Test-only adapter for software that inspects MPFR limbs, uses MPFR
 * macros, or constructs stack-backed values. Use the installed header for
 * the layout and declarations only. The linker must never load libmpfr. */
#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdatomic.h>
#include <unistd.h>
#include <stdint.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <gmp.h>
#define MPFR_USE_NO_MACRO
#include "standalone-native.h"
#include <mpfr.h>
#include "../convert.h"

_Static_assert(GMP_NUMB_BITS == 64 && sizeof(long) == 8, "LP64 without nails");

_Noreturn void unsupported(const char *name) {
    fprintf(stderr, "NUMKIT_UNSUPPORTED %s\n", name);
    fflush(stderr);
    _Exit(86);
}

#ifdef NUMKIT_MPFR_STANDALONE
/* The upstream tests directly reference these TLS symbols through
 * mpfr-impl.h macros. Here the adapter owns all five slots. */
_Thread_local mpfr_flags_t flags __asm__("__gmpfr_flags");
_Thread_local mpfr_exp_t emin __asm__("__gmpfr_emin") = MPFR_EMIN_DEFAULT;
_Thread_local mpfr_exp_t emax __asm__("__gmpfr_emax") = MPFR_EMAX_DEFAULT;
_Thread_local mpfr_prec_t precision __asm__("__gmpfr_default_fp_bit_precision") = 53;
_Thread_local mpfr_rnd_t rounding __asm__("__gmpfr_default_rounding_mode") = MPFR_RNDN;
/* tests_start_mpfr checks the compatibility header version before running. */
const char *mpfr_get_version(void) { return MPFR_VERSION_STRING; }
#else
#ifdef NUMKIT_MPFR_KERNELS
/* In the source build MPFR owns the thread's rounding flags and exponent
 * bounds. Both the adapter and upstream routines must see the same state. */
extern _Thread_local mpfr_flags_t flags __asm__("__gmpfr_flags");
extern _Thread_local mpfr_exp_t emin __asm__("__gmpfr_emin");
extern _Thread_local mpfr_exp_t emax __asm__("__gmpfr_emax");
#else
static _Thread_local mpfr_flags_t flags;
static _Thread_local mpfr_exp_t emin = MPFR_EMIN_DEFAULT, emax = MPFR_EMAX_DEFAULT;
#endif
static _Thread_local mpfr_prec_t precision = 53;
static _Thread_local mpfr_rnd_t rounding = MPFR_RNDN;

const char *mpfr_get_version(void) { return "numkit-test"; }
#endif
const char *mpfr_get_patches(void) { return ""; }
int mpfr_buildopt_tls_p(void) { return 1; }
void mpfr_free_cache(void) {}
void mpfr_free_cache2(mpfr_free_cache_t which) { (void)which; }
void mpfr_free_pool(void) {}

void mpfr_set_default_prec(mpfr_prec_t p) { precision = p; }
mpfr_prec_t mpfr_get_default_prec(void) { return precision; }
void mpfr_set_default_rounding_mode(mpfr_rnd_t r) {
    if ((unsigned)r <= MPFR_RNDF) rounding = r;
}
mpfr_rnd_t mpfr_get_default_rounding_mode(void) { return rounding; }
void mpfr_clear_flags(void) { flags = 0; }
mpfr_flags_t mpfr_flags_save(void) { return flags; }
mpfr_flags_t mpfr_flags_test(mpfr_flags_t mask) { return flags & mask; }
void mpfr_flags_clear(mpfr_flags_t mask) { flags &= ~mask; }
void mpfr_flags_set(mpfr_flags_t mask) { flags |= mask; }
void mpfr_flags_restore(mpfr_flags_t value, mpfr_flags_t mask) {
    flags = (flags & ~mask) | (value & mask);
}

#define FLAG(name, bit) \
    int mpfr_##name##_p(void) { return !!(flags & bit); } \
    void mpfr_set_##name(void) { flags |= bit; } \
    void mpfr_clear_##name(void) { flags &= ~bit; }

FLAG(inexflag, MPFR_FLAGS_INEXACT)
FLAG(nanflag, MPFR_FLAGS_NAN)
FLAG(erangeflag, MPFR_FLAGS_ERANGE)
FLAG(underflow, MPFR_FLAGS_UNDERFLOW)
FLAG(overflow, MPFR_FLAGS_OVERFLOW)
FLAG(divby0, MPFR_FLAGS_DIVBY0)

/* The upstream test macros use the entire signed half-range directly. */
#ifdef NUMKIT_MPFR_STANDALONE
#define EXP_LIMIT (__MPFR_EXP_MAX / 2)
#else
#define EXP_LIMIT MPFR_EMAX_DEFAULT
#endif
#define LIMIT(name) \
    mpfr_exp_t mpfr_get_##name(void) { return name; } \
    mpfr_exp_t mpfr_get_##name##_min(void) { return -EXP_LIMIT; } \
    mpfr_exp_t mpfr_get_##name##_max(void) { return EXP_LIMIT; } \
    int mpfr_set_##name(mpfr_exp_t e) { \
        if (e < -EXP_LIMIT || e > EXP_LIMIT) return 1; \
        name = e; \
        return 0; \
    }
LIMIT(emin)
LIMIT(emax)

/* Exact operands and the AGM iteration need room for products of two
 * in-range inputs and a carry. Restore the thread's limits and flags
 * before rounding the result for the caller. */
struct environment {
    mpfr_exp_t low, high;
    mpfr_flags_t status;
};

static struct environment widen(void) {
    struct environment saved = {emin, emax, flags};
    emin = 4 * MPFR_EMIN_DEFAULT;
    emax = 4 * MPFR_EMAX_DEFAULT;
    return saved;
}

static void restore(struct environment saved) {
    emin = saved.low;
    emax = saved.high;
    flags = saved.status;
}

#define EXACT_OPERAND(call) do { \
    struct environment saved = widen(); \
    if ((call) != 0) unsupported("inexact temporary operand"); \
    restore(saved); \
} while (0)

enum { ADAPTER_PREC_MAX = 1000000 };

static size_t limbs(mpfr_prec_t p) {
    if (p < 1 || p > ADAPTER_PREC_MAX)
        unsupported("precision");
    return (size_t)(p + 63) / 64;
}

void mpfr_init2(mpfr_ptr x, mpfr_prec_t p) {
#ifdef NUMKIT_MPFR_STANDALONE
    /* MPFR's test macros access the allocation size just before the limbs. */
    _Static_assert(sizeof(mp_size_t) == sizeof(mp_limb_t), "MPFR allocation prefix");
    size_t n = limbs(p);
    mp_limb_t *base = calloc(n + 1, sizeof(mp_limb_t));
    if (!base) abort();
    *(mp_size_t *)base = (mp_size_t)n;
    x->_mpfr_d = base + 1;
#else
    x->_mpfr_d = calloc(limbs(p), sizeof(mp_limb_t));
    if (!x->_mpfr_d) abort();
#endif
    x->_mpfr_prec = p;
    x->_mpfr_sign = 1;
    x->_mpfr_exp = __MPFR_EXP_NAN;
}

void mpfr_init(mpfr_ptr x) { mpfr_init2(x, precision); }
void mpfr_clear(mpfr_ptr x) {
#ifdef NUMKIT_MPFR_STANDALONE
    free(x->_mpfr_d - 1);
#else
    free(x->_mpfr_d);
#endif
    x->_mpfr_d = NULL;
}
void mpfr_swap(mpfr_ptr x, mpfr_ptr y) {
    __mpfr_struct t = *x;
    *x = *y;
    *y = t;
}

void mpfr_set_prec(mpfr_ptr x, mpfr_prec_t p) {
    mpfr_clear(x);
    mpfr_init2(x, p);
}

mpfr_prec_t mpfr_get_prec(mpfr_srcptr x) { return x->_mpfr_prec; }
mpfr_exp_t mpfr_get_exp(mpfr_srcptr x) { return x->_mpfr_exp; }
int mpfr_set_exp(mpfr_ptr x, mpfr_exp_t e) {
    if (e < emin || e > emax) return 1;
    x->_mpfr_exp = e;
    return 0;
}

void mpfr_set_nan(mpfr_ptr x) {
    x->_mpfr_exp = __MPFR_EXP_NAN;
    flags |= MPFR_FLAGS_NAN;
}
void mpfr_set_zero(mpfr_ptr x, int s) {
    x->_mpfr_exp = __MPFR_EXP_ZERO;
    x->_mpfr_sign = s < 0 ? -1 : 1;
}
void mpfr_set_inf(mpfr_ptr x, int s) {
    x->_mpfr_exp = __MPFR_EXP_INF;
    x->_mpfr_sign = s < 0 ? -1 : 1;
}
int mpfr_nan_p(mpfr_srcptr x) { return x->_mpfr_exp == __MPFR_EXP_NAN; }
int mpfr_inf_p(mpfr_srcptr x) { return x->_mpfr_exp == __MPFR_EXP_INF; }
int mpfr_zero_p(mpfr_srcptr x) { return x->_mpfr_exp == __MPFR_EXP_ZERO; }
int mpfr_number_p(mpfr_srcptr x) { return !mpfr_nan_p(x) && !mpfr_inf_p(x); }
int mpfr_regular_p(mpfr_srcptr x) { return x->_mpfr_exp > __MPFR_EXP_INF; }
int mpfr_signbit(mpfr_srcptr x) { return x->_mpfr_sign < 0; }
int mpfr_sgn(mpfr_srcptr x) {
    if (mpfr_nan_p(x)) {
        flags |= MPFR_FLAGS_ERANGE;
        return 0;
    }
    return mpfr_zero_p(x) ? 0 : x->_mpfr_sign;
}

/* MPFR stores the most significant bit at the top of the final limb.
 * Always import before writing a potentially aliased destination. */
static long unpack(mpz_ptr m, mpfr_srcptr x) {
    size_t size = limbs(x->_mpfr_prec);
    mpz_import(m, size, -1, sizeof(mp_limb_t), 0, 0, x->_mpfr_d);
    mpz_tdiv_q_2exp(m, m, size * 64 - x->_mpfr_prec);
    return x->_mpfr_exp - x->_mpfr_prec;
}

static void pack(mpfr_ptr x, mpz_ptr m, long e, int sign) {
    size_t size = limbs(x->_mpfr_prec);
    if (!mpz_sgn(m) || mpz_sizeinbase(m, 2) > (size_t)x->_mpfr_prec) abort();
    mpz_mul_2exp(m, m, size * 64 - mpz_sizeinbase(m, 2));
    mpz_export(x->_mpfr_d, NULL, -1, sizeof(mp_limb_t), 0, 0, m);
    x->_mpfr_sign = sign;
    x->_mpfr_exp = e;
}

static int away(int sign, mpfr_rnd_t r) {
    return r == MPFR_RNDA || r == (sign < 0 ? MPFR_RNDD : MPFR_RNDU);
}

static int extreme(mpfr_ptr x, int sign, int overflow, int outward) {
    flags |= MPFR_FLAGS_INEXACT | (overflow ? MPFR_FLAGS_OVERFLOW : MPFR_FLAGS_UNDERFLOW);
    if (overflow && outward) mpfr_set_inf(x, sign);
    else if (!overflow && !outward) mpfr_set_zero(x, sign);
    else {
        mpz_t m;
        mpz_init_set_ui(m, 1);
        if (overflow) {
            mpz_mul_2exp(m, m, x->_mpfr_prec);
            mpz_sub_ui(m, m, 1);
        }
        pack(x, m, overflow ? emax : emin, sign);
        mpz_clear(m);
    }
    return outward ? sign : -sign;
}

#ifdef NUMKIT_MPFR_STANDALONE
int mpfr_overflow(mpfr_ptr x, mpfr_rnd_t r, int sign) {
    return extreme(x, sign, 1, r == MPFR_RNDN || r == MPFR_RNDF || away(sign, r));
}
int mpfr_underflow(mpfr_ptr x, mpfr_rnd_t r, int sign) {
    return extreme(x, sign, 0, r == MPFR_RNDN || away(sign, r));
}
#endif

/* Round sign * n/d * 2^shift to a normalized significand. Both integers
 * are scratch space. Keeping the exponent separate avoids giant shifts. */
static int store(mpfr_ptr x, mpz_ptr n, mpz_ptr d, long shift, int sign, mpfr_rnd_t r) {
    if (!mpz_sgn(n)) {
        mpfr_set_zero(x, sign);
        return 0;
    }
    if (mpz_sgn(n) < 0 || mpz_sgn(d) <= 0) unsupported("invalid ratio");
    long e = (long)mpz_sizeinbase(n, 2) - (long)mpz_sizeinbase(d, 2);
    if (e < 0) mpz_mul_2exp(n, n, -e);
    else mpz_mul_2exp(d, d, e);
    if (mpz_cmp(n, d) >= 0) {
        e++;
        mpz_mul_2exp(d, d, 1);
    }
    if (shift > emax - e)
        return extreme(x, sign, 1, r == MPFR_RNDN || r == MPFR_RNDF || away(sign, r));
    /* One binade below emin, a carry at the requested precision can
     * still avoid underflow. Smaller inputs are below half the minimum. */
    if (shift < emin - e - 1)
        return extreme(x, sign, 0, away(sign, r));
    e += shift;
    mpz_mul_2exp(n, n, x->_mpfr_prec);
    int t = quotient(n, d, sign < 0, r == MPFR_RNDF ? MPFR_RNDN : r, 0);
    if (mpz_sizeinbase(n, 2) > (size_t)x->_mpfr_prec) {
        mpz_tdiv_q_2exp(n, n, 1);
        if (++e > emax) return extreme(x, sign, 1, 1);
    }
    if (e < emin) {
        /* Here the exact magnitude is at least half the minimum.
         * Only an exact power of two is the tie that rounds to zero. */
        int up = r == MPFR_RNDN ? t != 0 || mpz_popcount(n) != 1 : away(sign, r);
        return extreme(x, sign, 0, up);
    }
    if (t) flags |= MPFR_FLAGS_INEXACT;
    pack(x, n, e, sign);
    return t;
}

static int store_integer(mpfr_ptr x, mpz_ptr m, long e, int sign, mpfr_rnd_t r) {
    mpz_t d;
    mpz_init_set_ui(d, 1);
    int t = store(x, m, d, e, sign, r);
    mpz_clear(d);
    return t;
}

static int copy_shift(mpfr_ptr x, mpfr_srcptr y, long k, int sign, mpfr_rnd_t r) {
    if (mpfr_nan_p(y)) mpfr_set_nan(x);
    else if (mpfr_inf_p(y)) mpfr_set_inf(x, sign);
    else if (mpfr_zero_p(y)) mpfr_set_zero(x, sign);
    else {
        mpz_t m;
        mpz_init(m);
        long e = unpack(m, y);
        if (__builtin_add_overflow(e, k, &e)) e = k;
        int t = store_integer(x, m, e, sign, r);
        mpz_clear(m);
        return t;
    }
    x->_mpfr_sign = sign;
    return 0;
}

int mpfr_set4(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int s) {
#ifdef NUMKIT_MPFR_STANDALONE
    /* A dyadic value with exactly one excess bit is a midpoint. */
    if (r == MPFR_RNDNA)
        r = mpfr_min_prec(y) == x->_mpfr_prec + 1 ? MPFR_RNDA : MPFR_RNDN;
    /* Same-precision assignment preserves the exponent even if the
     * caller temporarily narrowed the range. mpfr_check_range is explicit. */
    if (x->_mpfr_prec == y->_mpfr_prec && mpfr_regular_p(y)) {
        if (x != y) memmove(x->_mpfr_d, y->_mpfr_d, limbs(y->_mpfr_prec) * sizeof(mp_limb_t));
        x->_mpfr_exp = y->_mpfr_exp;
        x->_mpfr_sign = s;
        return 0;
    }
#endif
    /* Like MPFR's raw faithful copy, truncate the significand without
     * setting inexact. Keep any range exception from the final store. */
    if (r == MPFR_RNDF && mpfr_regular_p(y) && y->_mpfr_exp >= emin && y->_mpfr_exp <= emax) {
        mpfr_flags_t saved = flags;
        copy_shift(x, y, 0, s, MPFR_RNDZ);
        flags = saved;
        return 0;
    }
    return copy_shift(x, y, 0, s, r);
}
int mpfr_set(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_set4(x, y, r, y->_mpfr_sign); }
int mpfr_abs(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_set4(x, y, r, 1); }
int mpfr_neg(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_set4(x, y, r, -y->_mpfr_sign); }
int mpfr_setsign(mpfr_ptr x, mpfr_srcptr y, int neg, mpfr_rnd_t r) {
    return mpfr_set4(x, y, r, neg ? -1 : 1);
}
int mpfr_copysign(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr z, mpfr_rnd_t r) {
    return mpfr_set4(x, y, r, z->_mpfr_sign);
}

int mpfr_prec_round(mpfr_ptr x, mpfr_prec_t p, mpfr_rnd_t r) {
    mpfr_t tmp;
    mpfr_init2(tmp, p);
    int t = mpfr_set(tmp, x, r);
    mpfr_swap(x, tmp);
    mpfr_clear(tmp);
    return t;
}

int mpfr_check_range(mpfr_ptr x, int t, mpfr_rnd_t r) {
    /* A previous rounding toward zero can land exactly halfway to
     * the minimum magnitude. The exact value was above that midpoint. */
    if (r == MPFR_RNDN && x->_mpfr_exp == emin - 1 &&
        (mpfr_signbit(x) ? t > 0 : t < 0) && mpfr_min_prec(x) == 1)
        return extreme(x, x->_mpfr_sign, 0, 1);
    if (mpfr_regular_p(x) && (x->_mpfr_exp < emin || x->_mpfr_exp > emax))
        return copy_shift(x, x, 0, x->_mpfr_sign, r);
    if (t && mpfr_inf_p(x)) flags |= MPFR_FLAGS_OVERFLOW;
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return t;
}

/* Scaling by an exact power of two has the same faithful choice as
 * assignment in range. Outside the range MPFR rounds outward. */
static int scale_binary(mpfr_ptr x, mpfr_srcptr y, long k, mpfr_rnd_t r) {
    if (r == MPFR_RNDF && mpfr_regular_p(y)) {
        if (k < emin - y->_mpfr_exp) return extreme(x, y->_mpfr_sign, 0, 1);
        if (k > emax - y->_mpfr_exp) return extreme(x, y->_mpfr_sign, 1, 1);
        __mpfr_struct a = *y;
        a._mpfr_exp += k;
        return mpfr_set(x, &a, r);
    }
    return copy_shift(x, y, k, y->_mpfr_sign, r);
}

#define SHIFT(name, type, delta) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, type k, mpfr_rnd_t r) { \
        return scale_binary(x, y, delta, r); \
    }
SHIFT(mul_2si, long, k)
SHIFT(div_2si, long, k == LONG_MIN ? LONG_MAX : -k)
SHIFT(mul_2ui, unsigned long, k > LONG_MAX ? LONG_MAX : (long)k)
SHIFT(div_2ui, unsigned long, k > LONG_MAX ? LONG_MIN : -(long)k)

int mpfr_set_z_2exp(mpfr_ptr x, mpz_srcptr z, mpfr_exp_t e, mpfr_rnd_t r) {
    mpz_t m;
    mpz_init(m);
    mpz_abs(m, z);
    int t = store_integer(x, m, e, mpz_sgn(z) < 0 ? -1 : 1, r);
    mpz_clear(m);
    return t;
}
int mpfr_set_z(mpfr_ptr x, mpz_srcptr z, mpfr_rnd_t r) { return mpfr_set_z_2exp(x, z, 0, r); }

#define SET_INTEGER(name, type) \
    int mpfr_set_##name##_2exp(mpfr_ptr x, type n, mpfr_exp_t e, mpfr_rnd_t r) { \
        mpz_t m; \
        mpz_init_set_##name(m, n); \
        int t = mpfr_set_z_2exp(x, m, e, r); \
        mpz_clear(m); \
        return t; \
    } \
    int mpfr_set_##name(mpfr_ptr x, type n, mpfr_rnd_t r) { \
        return mpfr_set_##name##_2exp(x, n, 0, r); \
    }
SET_INTEGER(si, long)
SET_INTEGER(ui, unsigned long)

int mpfr_set_q(mpfr_ptr x, mpq_srcptr q, mpfr_rnd_t r) {
    if (!mpz_sgn(mpq_denref(q))) {
        if (mpq_sgn(q)) mpfr_set_inf(x, mpq_sgn(q));
        else mpfr_set_nan(x);
        return 0;
    }
    mpz_t n, d;
    mpz_init(n);
    mpz_abs(n, mpq_numref(q));
    mpz_init_set(d, mpq_denref(q));
    int t = store(x, n, d, 0, mpq_sgn(q) < 0 ? -1 : 1, r);
    mpz_clears(n, d, NULL);
    return t;
}

int mpfr_set_d(mpfr_ptr x, double y, mpfr_rnd_t r) {
    int s = signbit(y) ? -1 : 1;
    if (isnan(y)) mpfr_set_nan(x);
    else if (isinf(y)) mpfr_set_inf(x, s);
    else if (y == 0) mpfr_set_zero(x, s);
    else {
        mpq_t q;
        mpq_init(q);
        mpq_set_d(q, y);
        int t = mpfr_set_q(x, q, r);
        mpq_clear(q);
        return t;
    }
    return 0;
}

mpfr_exp_t mpfr_get_z_2exp(mpz_ptr z, mpfr_srcptr x) {
    if (!mpfr_regular_p(x)) {
        if (!mpfr_zero_p(x)) flags |= MPFR_FLAGS_ERANGE;
        mpz_set_ui(z, 0);
        return emin;
    }
    long e = unpack(z, x);
    if (mpfr_signbit(x)) mpz_neg(z, z);
    return e;
}

void mpfr_get_q(mpq_ptr q, mpfr_srcptr x) {
    mpq_set_ui(q, 0, 1);
    if (!mpfr_regular_p(x)) {
        if (!mpfr_zero_p(x)) flags |= MPFR_FLAGS_ERANGE;
        return;
    }
    long e = mpfr_get_z_2exp(mpq_numref(q), x);
    if (e < -1000000 || e > 1000000) unsupported("rational exponent");
    if (e < 0) mpq_div_2exp(q, q, -e);
    else mpq_mul_2exp(q, q, e);
}

int mpfr_get_z(mpz_ptr z, mpfr_srcptr x, mpfr_rnd_t r) {
    if (!mpfr_regular_p(x)) {
        if (!mpfr_zero_p(x)) flags |= MPFR_FLAGS_ERANGE;
        mpz_set_ui(z, 0);
        return 0;
    }
    long e = unpack(z, x);
    if (e > 1000000) unsupported("integer exponent");
    int sign = x->_mpfr_sign;
    int t = 0;
    if (e >= 0) mpz_mul_2exp(z, z, e);
    else {
        mpz_t d;
        mpz_init_set_ui(d, 0);
        mpz_setbit(d, -e > x->_mpfr_prec + 1 ? x->_mpfr_prec + 1 : -e);
        /* For integer range checks faithful conversion must allow the
         * larger of the two possible magnitudes. */
        t = quotient(z, d, sign < 0, r == MPFR_RNDF ? MPFR_RNDA : r, 0);
        mpz_clear(d);
    }
    if (sign < 0) mpz_neg(z, z);
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return t;
}

double mpfr_get_d(mpfr_srcptr x, mpfr_rnd_t r) {
    int s = x->_mpfr_sign;
    if (mpfr_nan_p(x)) return NAN;
    if (mpfr_inf_p(x)) return s * INFINITY;
    if (mpfr_zero_p(x)) return s * 0.0;
    long e = x->_mpfr_exp;
    if (e > DBL_MAX_EXP) return s * (r == MPFR_RNDN || away(s, r) ? INFINITY : DBL_MAX);
    if (e < -1074) return s * (away(s, r) ? DBL_TRUE_MIN : 0.0);
    mpz_t m, d;
    mpz_inits(m, d, NULL);
    long step = e < DBL_MIN_EXP ? -1074 : e - DBL_MANT_DIG;
    long k = unpack(m, x) - step;
    if (k < 0) {
        mpz_setbit(d, -k);
        quotient(m, d, s < 0, r, 0);
    } else mpz_mul_2exp(m, m, k);
    double y = ldexp(mpz_get_d(m), (int)step);
    mpz_clears(m, d, NULL);
    return s * y;
}

int mpfr_urandomb(mpfr_ptr x, gmp_randstate_t state) {
    mpz_t z;
    mpz_init(z);
    mpz_urandomb(z, state, x->_mpfr_prec);
    /* A uniform bit string must be represented exactly. Rounding a
     * sample to a range boundary would bias the distribution. */
    long e = (long)mpz_sizeinbase(z, 2) - x->_mpfr_prec;
    int t;
    if (mpz_sgn(z) && (e < emin || e > emax)) {
        mpfr_set_nan(x);
        t = 1;
    } else t = mpfr_set_z_2exp(x, z, -x->_mpfr_prec, MPFR_RNDN);
    mpz_clear(z);
    return t;
}

/* Compare the leading exponents first. Only equal exponents require
 * aligning significands. No allocation depends on the exponent range. */
int mpfr_cmp3(mpfr_srcptr x, mpfr_srcptr y, int sign) {
    if (mpfr_nan_p(x) || mpfr_nan_p(y)) {
        flags |= MPFR_FLAGS_ERANGE;
        return 0;
    }
    int a = mpfr_sgn(x), b = mpfr_sgn(y) * sign;
    if (a != b) return (a > b) - (a < b);
    if (!a) return 0;
    if (mpfr_inf_p(x) || mpfr_inf_p(y))
        return a * (mpfr_inf_p(x) - mpfr_inf_p(y));
    if (x->_mpfr_exp != y->_mpfr_exp) return x->_mpfr_exp > y->_mpfr_exp ? a : -a;
    size_t i = limbs(x->_mpfr_prec), j = limbs(y->_mpfr_prec);
    while (i || j) {
        mp_limb_t u = i ? x->_mpfr_d[--i] : 0;
        mp_limb_t v = j ? y->_mpfr_d[--j] : 0;
        if (u != v) return u > v ? a : -a;
    }
    return 0;
}

int mpfr_cmp(mpfr_srcptr x, mpfr_srcptr y) { return mpfr_cmp3(x, y, 1); }
int mpfr_cmpabs(mpfr_srcptr x, mpfr_srcptr y) {
    return x->_mpfr_sign * mpfr_cmp3(x, y, x->_mpfr_sign * y->_mpfr_sign);
}
#define REL(name, op) \
    int mpfr_##name##_p(mpfr_srcptr x, mpfr_srcptr y) { \
        return !mpfr_nan_p(x) && !mpfr_nan_p(y) && mpfr_cmp(x, y) op 0; \
    }
REL(equal, ==)
REL(less, <)
REL(greater, >)
REL(lessequal, <=)
REL(greaterequal, >=)
REL(lessgreater, !=)
int mpfr_unordered_p(mpfr_srcptr x, mpfr_srcptr y) { return mpfr_nan_p(x) || mpfr_nan_p(y); }

#define CMP_INTEGER(name, type) \
    int mpfr_cmp_##name##_2exp(mpfr_srcptr x, type y, mpfr_exp_t e) { \
        mpfr_t tmp; \
        mpfr_init2(tmp, 64); \
        /* Keep a normalized significand even at extreme exponents. */ \
        EXACT_OPERAND(mpfr_set_##name(tmp, y, MPFR_RNDN)); \
        if (y) { \
            if (e > EXP_LIMIT) e = EXP_LIMIT; \
            if (e < -EXP_LIMIT - 65) e = -EXP_LIMIT - 65; \
            tmp->_mpfr_exp += e; \
        } \
        int cmp = mpfr_cmp(x, tmp); \
        mpfr_clear(tmp); \
        return cmp; \
    } \
    int mpfr_cmp_##name(mpfr_srcptr x, type y) { return mpfr_cmp_##name##_2exp(x, y, 0); }
CMP_INTEGER(si, long)
CMP_INTEGER(ui, unsigned long)

int mpfr_cmp_d(mpfr_srcptr x, double y) {
    mpfr_t tmp;
    mpfr_init2(tmp, DBL_MANT_DIG);
    EXACT_OPERAND(mpfr_set_d(tmp, y, MPFR_RNDN));
    int cmp = mpfr_cmp(x, tmp);
    mpfr_clear(tmp);
    return cmp;
}
int mpfr_cmp_q(mpfr_srcptr x, mpq_srcptr y) {
    if (!mpz_sgn(mpq_denref(y))) {
        int sign = mpq_sgn(y);
        if (!sign || mpfr_nan_p(x)) {
            flags |= MPFR_FLAGS_ERANGE;
            return 0;
        }
        return mpfr_inf_p(x) && x->_mpfr_sign == sign ? 0 : -sign;
    }
    if (!mpfr_number_p(x)) return mpfr_sgn(x);
    mpq_t q;
    mpq_init(q);
    mpfr_get_q(q, x);
    int cmp = mpq_cmp(q, y);
    mpq_clear(q);
    return (cmp > 0) - (cmp < 0);
}
int mpfr_cmp_z(mpfr_srcptr x, mpz_srcptr y) {
    mpq_t q;
    mpq_init(q);
    mpq_set_z(q, y);
    int cmp = mpfr_cmp_q(x, q);
    mpq_clear(q);
    return cmp;
}

mpfr_prec_t mpfr_min_prec(mpfr_srcptr x) {
    if (!mpfr_regular_p(x)) return 0;
    mpz_t m;
    mpz_init(m);
    unpack(m, x);
    long p = x->_mpfr_prec - (long)mpz_scan1(m, 0);
    mpz_clear(m);
    return p;
}
int mpfr_integer_p(mpfr_srcptr x) {
    return mpfr_zero_p(x) || (mpfr_regular_p(x) && mpfr_min_prec(x) <= x->_mpfr_exp);
}

static void adjacent(mpfr_ptr x, int dir) {
    if (mpfr_nan_p(x)) { mpfr_set_nan(x); return; }
    int s = x->_mpfr_sign;
    long p = x->_mpfr_prec, e = x->_mpfr_exp;
    mpz_t m;
    mpz_init(m);
    if (mpfr_zero_p(x)) {
        mpz_set_ui(m, 1);
        pack(x, m, emin, dir);
    } else if (mpfr_inf_p(x)) {
        if (s != dir) {
            mpz_setbit(m, p);
            mpz_sub_ui(m, m, 1);
            pack(x, m, emax, s);
        }
    } else {
        unpack(m, x);
        if (s == dir) {
            mpz_add_ui(m, m, 1);
            if ((long)mpz_sizeinbase(m, 2) > p) {
                mpz_set_ui(m, 1);
                ++e;
            }
        } else {
            if (mpz_popcount(m) == 1) {
                mpz_mul_2exp(m, m, 1);
                --e;
            }
            mpz_sub_ui(m, m, 1);
        }
        if (e > emax) mpfr_set_inf(x, s);
        else if (e < emin) mpfr_set_zero(x, s);
        else pack(x, m, e, s);
    }
    mpz_clear(m);
}
void mpfr_nextabove(mpfr_ptr x) { adjacent(x, 1); }
void mpfr_nextbelow(mpfr_ptr x) { adjacent(x, -1); }
void mpfr_nexttoward(mpfr_ptr x, mpfr_srcptr y) {
    if (mpfr_unordered_p(x, y)) mpfr_set_nan(x);
    else {
        int c = mpfr_cmp(x, y);
        if (c) adjacent(x, -c);
    }
}

void mpfr_inits2(mpfr_prec_t p, mpfr_ptr x, ...) {
    va_list ap;
    va_start(ap, x);
    while (x) {
        mpfr_init2(x, p);
        x = va_arg(ap, mpfr_ptr);
    }
    va_end(ap);
}
void mpfr_clears(mpfr_ptr x, ...) {
    va_list ap;
    va_start(ap, x);
    while (x) {
        mpfr_clear(x);
        x = va_arg(ap, mpfr_ptr);
    }
    va_end(ap);
}

/* Bound base^power by [lo, hi] times 2^shift without materializing
 * enormous powers. The binary shift may exceed long even when the
 * exponent in the input radix fits. */
static __int128 power_bounds(mpz_ptr lo, mpz_ptr hi, unsigned base,
                             unsigned long power, long p) {
    if (!(base & (base - 1))) {
        mpz_set_ui(lo, 1);
        mpz_set_ui(hi, 1);
        return (__int128)power * __builtin_ctz(base);
    }
    /* A direct power costs at most six bits per digit for bases <= 62. */
    if (power <= (unsigned long)p) {
        mpz_ui_pow_ui(lo, base, power);
        mpz_set(hi, lo);
        return 0;
    }
    __int128 shift = 0;
    mpz_set_ui(lo, 1);
    mpz_set_ui(hi, 1);
    for (unsigned long bit =
             1UL << ((sizeof(unsigned long) * CHAR_BIT - 1) - __builtin_clzl(power));
         bit; bit >>= 1) {
        mpz_mul(lo, lo, lo);
        mpz_mul(hi, hi, hi);
        shift *= 2;
        if (power & bit) {
            mpz_mul_ui(lo, lo, base);
            mpz_mul_ui(hi, hi, base);
        }
        long excess = (long)mpz_sizeinbase(hi, 2) - p;
        if (excess > 0) {
            mpz_fdiv_q_2exp(lo, lo, excess);
            mpz_cdiv_q_2exp(hi, hi, excess);
            shift += excess;
        }
    }
    return shift;
}

/* Beyond this range store() will necessarily overflow or underflow.
 * Keep the sign so it can still apply directed rounding and set flags. */
static long clamp_shift(__int128 shift) {
    return shift > LONG_MAX ? LONG_MAX : shift < LONG_MIN ? LONG_MIN : (long)shift;
}

static int large_input(mpfr_ptr x, mpz_srcptr n, unsigned base, long scale,
                       int sign, mpfr_rnd_t r) {
    if (!mpz_sgn(n)) { mpfr_set_zero(x, sign); return 0; }
    unsigned long power = scale < 0 ? -(unsigned long)scale : (unsigned long)scale;
    mpz_t lo, hi, u, v;
    mpz_inits(lo, hi, u, v, NULL);
    mpfr_t check;
    mpfr_init2(check, x->_mpfr_prec);
    mpfr_flags_t saved = flags;
    long bits = x->_mpfr_prec + mpz_sizeinbase(n, 2) + 128;
    int right;
    for (;; bits *= 2) {
        __int128 shift = power_bounds(lo, hi, base, power, bits);
        if (scale > 0) {
            mpz_mul(u, n, lo);
            mpz_mul(v, n, hi);
            mpz_set_ui(lo, 1);
            mpz_set_ui(hi, 1);
        } else {
            mpz_set(u, n);
            mpz_set(v, n);
            shift = -shift;
        }
        int left = store(check, u, hi, clamp_shift(shift), sign, r);
        mpfr_flags_t first = flags;
        flags = saved;
        right = store(x, v, lo, clamp_shift(shift), sign, r);
        if (left == right && flags == first && mpfr_equal_p(check, x)) break;
        flags = saved;
    }
    mpfr_clear(check);
    mpz_clears(lo, hi, u, v, NULL);
    return right;
}

int mpfr_strtofr(mpfr_ptr x, const char *s, char **end, int base, mpfr_rnd_t r) {
    if (end) *end = (char *)s;
    while (isspace((unsigned char)*s)) ++s;
    int sign = *s == '-' ? -1 : 1;
    if (*s == '-' || *s == '+') ++s;
    const char *special[] = {"@nan@", "@inf@", "nan", "infinity", "inf"};
    for (size_t i = 0; i < (base <= 16 ? 5u : 2u); ++i) {
        size_t len = strlen(special[i]);
        if (!strncasecmp(s, special[i], len)) {
            if (i == 0 || i == 2) mpfr_set_nan(x);
            else mpfr_set_inf(x, sign);
            s += len;
            if ((i == 0 || i == 2) && *s == '(') {
                const char *q = s + 1;
                while (isalnum((unsigned char)*q) || *q == '_') ++q;
                if (*q == ')') s = q + 1;
            }
            if (end) *end = (char *)s;
            return 0;
        }
    }
    const char *start = s;
    if ((!base || base == 16) && !strncasecmp(s, "0x", 2)) { base = 16; s += 2; }
    else if ((!base || base == 2) && !strncasecmp(s, "0b", 2)) { base = 2; s += 2; }
    if (!base) base = 10;
    if (base < 2 || base > 62) unsupported("input radix");
    int point = 0, any = 0;
    long scale = 0, binary = 0;
    mpz_t n, d;
    mpz_init(n);
    mpz_init_set_ui(d, 1);
    for (;; s++) {
        int c = (unsigned char)*s;
        if (c == '.' && !point) { point = 1; continue; }
        int v = isdigit(c) ? c - '0' :
                c >= 'A' && c <= 'Z' ? 10 + c - 'A' :
                c >= 'a' && c <= 'z' ? (base > 36 ? 36 : 10) + c - 'a' : base;
        if (v >= base) break;
        any = 1;
        mpz_mul_ui(n, n, base);
        mpz_add_ui(n, n, v);
        scale -= point;
    }
    if (any) {
        int c = tolower((unsigned char)*s);
        if (c == '@' || (c == 'e' && base <= 10) || (c == 'p' && (base == 2 || base == 16))) {
            char *tail;
            long e = strtol(s + 1, &tail, 10);
            if (tail != s + 1 && !isspace((unsigned char)s[1])) {
                s = tail;
                if (c == 'p') binary = e;
                else scale = clamp_shift((__int128)scale + e);
            }
        }
        if (end) *end = (char *)s;
    } else if (*start == '0') {
        /* An empty 0x or 0b prefix still consumes the leading zero. */
        if (end) *end = (char *)start + 1;
    } else sign = 1;
    if (base == 2 || base == 16) {
        binary = clamp_shift(binary + (__int128)scale * (base == 16 ? 4 : 1));
    } else {
        long bits = x->_mpfr_prec + mpz_sizeinbase(n, 2);
        if (scale < -bits || scale > bits) {
            int t = large_input(x, n, base, scale, sign, r);
            mpz_clears(n, d, NULL);
            return t;
        }
        mpz_ui_pow_ui(d, base, labs(scale));
        if (scale > 0) {
            mpz_mul(n, n, d);
            mpz_set_ui(d, 1);
        }
    }
    int t = store(x, n, d, binary, sign, r);
    mpz_clears(n, d, NULL);
    return t;
}
int mpfr_set_str(mpfr_ptr x, const char *s, int base, mpfr_rnd_t r) {
    char *end;
    mpfr_strtofr(x, s, &end, base, r);
    return end != s && !*end ? 0 : -1;
}
int mpfr_init_set_str(mpfr_ptr x, const char *s, int base, mpfr_rnd_t r) {
    mpfr_init(x);
    return mpfr_set_str(x, s, base, r);
}
size_t mpfr_inp_str(mpfr_ptr x, FILE *file, int base, mpfr_rnd_t r) {
    if (!file) file = stdin;
    char *token = NULL;
    int start, length;
    if (fscanf(file, " %n%ms%n", &start, &token, &length) != 1) return 0;
    /* A NUL inside a token must not turn a malformed number into a
     * valid prefix. Include leading whitespace in the returned count. */
    int err = strlen(token) != (size_t)(length - start) || mpfr_set_str(x, token, base, r);
    free(token);
    return err ? 0 : (size_t)length;
}

/* Transfer a finite dyadic exactly, then call the numkit Decimal kernels.
 * Bound decimal expansion independently of the binary exponent limits. */
enum { MIN_DYADIC_SHIFT = -143067, MAX_DYADIC_SHIFT = 332192 };
static numkit_decimal *decimal(mpfr_srcptr x) {
    if (mpfr_nan_p(x)) return parse("NaN");
    if (mpfr_inf_p(x)) return parse(mpfr_signbit(x) ? "-Infinity" : "Infinity");
    if (mpfr_zero_p(x)) return parse(mpfr_signbit(x) ? "-0" : "0");
    mpz_t m;
    mpz_init(m);
    long shift = unpack(m, x);
    /* Limit the extra factor to 100000 decimal digits: 2^k for an
     * integer, 5^(-k) for a fraction. Discount binary trailing zeros
     * before rejecting an otherwise compact fractional input. */
    if (shift < MIN_DYADIC_SHIFT) {
        long zeros = (long)mpz_scan1(m, 0);
        mpz_tdiv_q_2exp(m, m, zeros);
        shift += zeros;
    }
    if (shift < MIN_DYADIC_SHIFT || shift > MAX_DYADIC_SHIFT) {
        fprintf(stderr, "Decimal input: exponent=%ld precision=%ld shift=%ld\n",
                x->_mpfr_exp, x->_mpfr_prec, shift);
        unsupported("decimal expansion");
    }
    numkit_decimal *v = dyadic(m, shift, mpfr_signbit(x));
    mpz_clear(m);
    return v;
}

static int mode(mpfr_rnd_t r) {
    switch (r) {
    case MPFR_RNDF: /* Nearest is one of the faithful results. */
    case MPFR_RNDN: return NUMKIT_ROUNDING_HALF_EVEN;
    case MPFR_RNDZ: return NUMKIT_ROUNDING_DOWN;
    case MPFR_RNDU: return NUMKIT_ROUNDING_CEILING;
    case MPFR_RNDD: return NUMKIT_ROUNDING_FLOOR;
    case MPFR_RNDA: return NUMKIT_ROUNDING_UP;
    default: unsupported("rounding mode");
    }
}

/* Mark the first completed numkit arithmetic call in each test process.
 * A consumer can legitimately execute tests that never need floating point. */
static void record_arithmetic(void) {
    static atomic_flag seen = ATOMIC_FLAG_INIT;
    if (atomic_flag_test_and_set_explicit(&seen, memory_order_relaxed)) return;
    const char *path = getenv("NUMKIT_TEST_TRACE");
    if (!path) return;
    char exe[PATH_MAX];
    ssize_t n = readlink("/proc/self/exe", exe, sizeof exe - 1);
    if (n < 0 || (size_t)n == sizeof exe - 1) abort();
    exe[n] = 0;
    FILE *log = fopen(path, "a");
    if (!log || fprintf(log, "%s\n", exe) < 0 || fclose(log)) abort();
}


static int finish_scaled(mpfr_ptr x, numkit_decimal_result z, mpfr_rnd_t r, long shift) {
    numkit_decimal *v = z.value;
    int sign = numkit_decimal_is_negative(v) ? -1 : 1;
    int t = 0;
    if (z.flags & (NUMKIT_STATUS_INTERNAL | NUMKIT_STATUS_INSUFFICIENT_STORAGE))
        unsupported("Decimal working precision");
    if (z.flags & NUMKIT_STATUS_DIVISION_BY_ZERO) flags |= MPFR_FLAGS_DIVBY0;
    /* Preserve directed rounding even for a clamped Decimal overflow.
     * Decimal has emax = 10^18 - 1, and 10^k > 2^(3k) for k > 0.
     * Beyond this conservative bound the binary result may still fit. */
    if (z.flags & NUMKIT_STATUS_OVERFLOW) {
        if ((__int128)emax - shift > (__int128)3000000000000000000LL)
            unsupported("binary range exceeds Decimal overflow bound");
        t = extreme(x, sign, 1, r == MPFR_RNDN || r == MPFR_RNDF || away(sign, r));
    } else switch (numkit_decimal_class(v)) {
    case NUMKIT_CLASS_SIGNALING_NAN:
    case NUMKIT_CLASS_QUIET_NAN:
        mpfr_set_nan(x);
        break;
    case NUMKIT_CLASS_POSITIVE_INFINITY:
    case NUMKIT_CLASS_NEGATIVE_INFINITY:
        mpfr_set_inf(x, sign);
        break;
    case NUMKIT_CLASS_POSITIVE_ZERO:
    case NUMKIT_CLASS_NEGATIVE_ZERO:
        mpfr_set_zero(x, sign);
        break;
    default: {
        mpz_t n, d;
        mpz_inits(n, d, NULL);
        if (ratio(n, d, v)) {
            /* Reuse the bounded power conversion for large decimal scales.
             * Expanding 10^scale as an exact integer can exhaust memory. */
            if (shift) unsupported("scaled decimal exponent");
            char *s = text(v), *end;
            t = mpfr_strtofr(x, s, &end, 10, r);
            if (*end) unsupported("decimal result conversion");
            free(s);
        } else {
            t = store(x, n, d, shift, sign, r);
        }
        mpz_clears(n, d, NULL);
    }
    }
    numkit_decimal_free(v);
    record_arithmetic();
    return t;
}

static int finish(mpfr_ptr x, numkit_decimal_result z, mpfr_rnd_t r) {
    return finish_scaled(x, z, r, 0);
}

static uint32_t work(mpfr_srcptr x) {
    return (uint32_t)((x->_mpfr_prec * 30103 + 99999) / 100000 + 32);
}

/* A high-precision input can put the result arbitrarily close to a
 * rounding boundary at a much lower destination precision. Keep guard
 * digits beyond both precisions, still an approximation for hard cases. */
static uint32_t unary_work(mpfr_srcptr x, mpfr_srcptr y) {
    return work(x->_mpfr_prec >= y->_mpfr_prec ? x : y);
}

/* Carry the common binary scale separately. For addition, a nonzero
 * addend below both the stored and destination least significant bits
 * can only break a tie or affect directed rounding. Keep its sign and
 * a nonzero sticky contribution, without expanding a billion places. */
static long normalized(__mpfr_struct *x) {
    if (!mpfr_regular_p(x)) return 0;
    long e = x->_mpfr_exp;
    x->_mpfr_exp = 0;
    return e;
}

static long align_pair(__mpfr_struct *a, __mpfr_struct *b, long p) {
    long e = mpfr_regular_p(a) ? a->_mpfr_exp : 0;
    if (mpfr_regular_p(b) && (!mpfr_regular_p(a) || b->_mpfr_exp > e))
        e = b->_mpfr_exp;
    if (a->_mpfr_prec > p) p = a->_mpfr_prec;
    if (b->_mpfr_prec > p) p = b->_mpfr_prec;
    if (mpfr_regular_p(a) && (a->_mpfr_exp -= e) < -p - 4) a->_mpfr_exp = -p - 4;
    if (mpfr_regular_p(b) && (b->_mpfr_exp -= e) < -p - 4) b->_mpfr_exp = -p - 4;
    return e;
}

#if defined(NUMKIT_MPFR_KERNELS) || defined(NUMKIT_MPFR_STANDALONE)
/* MPFR 4.2.1 can pass internal unbounded floats to add/sub. Their
 * exponent field is a sentinel. Ask the release's own UBF accessor for
 * differences before copying the public prefix loses the mpz exponent. */
extern mpfr_exp_t mpfr_ubf_diff_exp(mpfr_srcptr, mpfr_srcptr);
static long align_unbounded(mpfr_ptr a, mpfr_ptr b, mpfr_srcptr y, mpfr_srcptr w, long p) {
    mpfr_srcptr high = !mpfr_regular_p(y) ||
        (mpfr_regular_p(w) && mpfr_ubf_diff_exp(y, w) < 0) ? w : y;
    __mpfr_struct unit = *high;
    unit._mpfr_exp = 0;
    long scale = mpfr_ubf_diff_exp(high, &unit);
    if (a->_mpfr_prec > p) p = a->_mpfr_prec;
    if (b->_mpfr_prec > p) p = b->_mpfr_prec;
    if (mpfr_regular_p(y)) {
        long gap = mpfr_ubf_diff_exp(y, high);
        a->_mpfr_exp = gap < -p - 4 ? -p - 4 : gap;
    }
    if (mpfr_regular_p(w)) {
        long gap = mpfr_ubf_diff_exp(w, high);
        b->_mpfr_exp = gap < -p - 4 ? -p - 4 : gap;
    }
    return scale;
}
#endif

static int arithmetic(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r, char op) {
    __mpfr_struct left = *y, right = *w;
    long shift;
    if (op == '+' || op == '-') {
#if defined(NUMKIT_MPFR_KERNELS) || defined(NUMKIT_MPFR_STANDALONE)
        if (y->_mpfr_exp == __MPFR_EXP_INF + 1 || w->_mpfr_exp == __MPFR_EXP_INF + 1)
            shift = align_unbounded(&left, &right, y, w, x->_mpfr_prec);
        else
#endif
            shift = align_pair(&left, &right, x->_mpfr_prec);
        /* Align the integers on a common binary grid instead of
         * constructing two exact decimal fractions with long tails. */
        if (mpfr_regular_p(&left) && mpfr_regular_p(&right)) {
            long bits = left._mpfr_prec - left._mpfr_exp;
            long other = right._mpfr_prec - right._mpfr_exp;
            if (other > bits) bits = other;
            left._mpfr_exp += bits;
            right._mpfr_exp += bits;
            if (__builtin_sub_overflow(shift, bits, &shift)) shift = LONG_MIN;
        }
    } else {
        shift = normalized(&left);
        long rhs = normalized(&right);
        shift += op == '*' ? rhs : -rhs;
        if (op == '/' && mpfr_regular_p(&left) && mpfr_regular_p(&right)) {
            /* An equal scale cancels in the quotient. Pass integers to
             * Decimal without changing the normalized ratio. */
            long bits = left._mpfr_prec > right._mpfr_prec ? left._mpfr_prec : right._mpfr_prec;
            left._mpfr_exp = right._mpfr_exp = bits;
        }
        if (op == '*' && mpfr_regular_p(&left) && mpfr_regular_p(&right)) {
            /* Multiply integer significands. A fractional normalization
             * would expand 5^precision for each dense binary operand. */
            left._mpfr_exp = left._mpfr_prec;
            right._mpfr_exp = right._mpfr_prec;
            long bits = left._mpfr_prec + right._mpfr_prec;
            /* Even adding both significand lengths back to LONG_MIN
             * leaves the result below MPFR's smallest exponent. */
            if (__builtin_sub_overflow(shift, bits, &shift)) shift = LONG_MIN;
        }
    }
    numkit_decimal *a = decimal(&left), *b = decimal(&right);
    numkit_decimal_result z;
    uint32_t p = NUMKIT_MAX_PRECISION;
    switch (op) {
    case '+': z = numkit_decimal_add(a, b, p, mode(r)); break;
    case '-': z = numkit_decimal_sub(a, b, p, mode(r)); break;
    case '*': z = numkit_decimal_mul(a, b, p, mode(r)); break;
    default:
        /* A normalized ratio of b-bit integers is at least 2^(-b-p-2)
         * from any p-bit rounding boundary it doesn't equal. Also allow
         * enough decimal places for an exact dyadic midpoint. */
        p = unary_work(y, w) + work(x);
        if (p < x->_mpfr_prec + 2) p = x->_mpfr_prec + 2;
        z = numkit_decimal_div(a, b, p, mode(r));
        break;
    }
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    return finish_scaled(x, z, r, shift);
}

#define ARITH(name, op) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) { \
        return arithmetic(x, y, w, r, op); \
    }

ARITH(add, '+')
ARITH(sub, '-')
ARITH(mul, '*')
ARITH(div, '/')

int mpfr_sqrt(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    __mpfr_struct reduced = *y;
    long shift = 0;
    if (mpfr_regular_p(y)) {
        shift = y->_mpfr_exp / 2;
        reduced._mpfr_exp -= 2 * shift;
    }
    numkit_decimal *a = decimal(&reduced);
    /* Preserve small differences from an exact square even when the
     * input has many more bits than the destination. */
    uint32_t digits = 2 * x->_mpfr_prec + 32;
    if (work(y) > digits) digits = work(y);
    numkit_decimal_result z = numkit_decimal_sqrt(a, digits, mode(r));
    numkit_decimal_free(a);
    return finish_scaled(x, z, r, shift);
}


void mpfr_inits(mpfr_ptr x, ...) {
    va_list ap;
    va_start(ap, x);
    while (x) {
        mpfr_init(x);
        x = va_arg(ap, mpfr_ptr);
    }
    va_end(ap);
}

int mpfr_mul_2exp(mpfr_ptr x, mpfr_srcptr y, unsigned long k, mpfr_rnd_t r) {
    return mpfr_mul_2ui(x, y, k, r);
}
int mpfr_div_2exp(mpfr_ptr x, mpfr_srcptr y, unsigned long k, mpfr_rnd_t r) {
    return mpfr_div_2ui(x, y, k, r);
}

/* Distinguish exact zero from the neighborhoods of 0 and 1. For tiny
 * arguments the correction is smaller than half a source or destination
 * ulp but its direction still matters when the source is representable. */
static int tiny(mpfr_srcptr x, mpfr_srcptr y) {
    return mpfr_regular_p(y) && y->_mpfr_exp < -x->_mpfr_prec - y->_mpfr_prec - 4;
}

/* For the odd circular and hyperbolic functions using this test,
 * |f(y)-y| < |y|^3 when |y| < 1/2.
 * With p bits covering both operands and e the input exponent, even
 * the midpoint immediately below a power of two is at least 2^(e-p-2)
 * from y unless y itself is a midpoint. */
static int tiny_cubic(mpfr_srcptr x, mpfr_srcptr y) {
    long p = x->_mpfr_prec;
    if (!mpfr_regular_p(y) || y->_mpfr_exp > -(p + 3) / 2) return 0;
    return y->_mpfr_prec <= p || y->_mpfr_exp <= -(mpfr_min_prec(y) + 3) / 2;
}

static int near_value(mpfr_ptr x, mpfr_srcptr y, int direction, mpfr_rnd_t r) {
    /* A signed bit below both significands and all rounding midpoints
     * preserves the side of the boundary. Round and check range once,
     * including when stepping inward from the minimum normal. */
    long extra = 3;
    if (x->_mpfr_prec > y->_mpfr_prec) extra += x->_mpfr_prec - y->_mpfr_prec;
    mpz_t m;
    mpz_init(m);
    long shift = unpack(m, y) - extra;
    mpz_mul_2exp(m, m, extra);
    if (direction == y->_mpfr_sign) mpz_add_ui(m, m, 1);
    else mpz_sub_ui(m, m, 1);
    int t = store_integer(x, m, shift, y->_mpfr_sign, r);
    mpz_clear(m);
    return t;
}
#ifdef NUMKIT_MPFR_STANDALONE
/* The fourth argument describes the first rounding. The exact value lies
 * on the opposite side of y from the direction of that rounding. */
int mpfr_set_1_2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int inexact) {
    if (!inexact || !mpfr_regular_p(y)) return mpfr_set(x, y, r);
    return near_value(x, y, inexact < 0 ? 1 : -1, r);
}
#endif

static int near_one(mpfr_ptr x, int direction, mpfr_rnd_t r) {
    mpfr_t one;
    mpfr_init2(one, 2);
    EXACT_OPERAND(mpfr_set_ui(one, 1, MPFR_RNDN));
    int t = near_value(x, one, direction, r);
    mpfr_clear(one);
    return t;
}

/* Decimal ln(0) returns -Infinity without signaling division by zero.
 * MPFR requires this flag even though the ternary result is zero. */
static int log_pole(mpfr_ptr x) {
    mpfr_set_inf(x, -1);
    flags |= MPFR_FLAGS_DIVBY0;
    return 0;
}

/* Keep ln(y) in Decimal until the change of base is complete. Even
 * when log10(y) fits, ln(y) may exceed the caller's exponent limit. */
static numkit_decimal_result natural_log(mpfr_srcptr y, uint32_t p, mpfr_rnd_t r) {
    __mpfr_struct m = *y;
    long e = 0;
    if (mpfr_regular_p(y) && labs(y->_mpfr_exp) > 1024) e = normalized(&m);
    numkit_decimal *a = decimal(&m);
    numkit_decimal_result z = numkit_decimal_log(a, p, mode(r));
    numkit_decimal_free(a);
    if (e) {
        numkit_decimal *two = parse("2");
        numkit_decimal *ln2 = numkit_decimal_log(two, p, mode(r)).value;
        char buf[40];
        snprintf(buf, sizeof buf, "%ld", e);
        numkit_decimal *k = parse(buf), *prev = z.value;
        z = numkit_decimal_fma(k, ln2, prev, p, mode(r));
        numkit_decimal_free(k);
        numkit_decimal_free(two);
        numkit_decimal_free(ln2);
        numkit_decimal_free(prev);
    }
    return z;
}

int mpfr_log(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_zero_p(y)) return log_pole(x);
    return finish(x, natural_log(y, unary_work(x, y), r), r);
}

/* Compute exp(a) as exp(a - k*ln(2)) * 2^k for large a. The final
 * binary exponent adjustment is exact and performed before range checks. */
static int exp_scaled(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, long adjust, int sign) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > 62) {
        int overflow = !mpfr_signbit(y);
        return extreme(x, sign, overflow, (overflow && r == MPFR_RNDN) || away(sign, r));
    }
    uint32_t p = unary_work(x, y);
    numkit_decimal *a = decimal(y);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10) {
        /* Only the rough quotient needs a floating approximation. At
         * |y| < 2^62 it fits in long. The Decimal FMA uses all bits of
         * y and enough digits of ln(2) for the 19-digit multiplier. */
        struct environment saved = widen();
        long k = (long)(mpfr_get_ld(y, MPFR_RNDN) / logl(2.0L));
        restore(saved);
        char buf[40];
        snprintf(buf, sizeof buf, "%ld", -k);
        numkit_decimal *minus = parse(buf), *two = parse("2");
        numkit_decimal *ln2 = numkit_decimal_log(two, p + 20, mode(r)).value;
        numkit_decimal *prev = a;
        a = numkit_decimal_fma(minus, ln2, prev, p, mode(r)).value;
        numkit_decimal_free(prev);
        numkit_decimal_free(minus);
        numkit_decimal_free(two);
        numkit_decimal_free(ln2);
        adjust += k;
    }
    numkit_decimal_result z = numkit_decimal_exp(a, p, mode(r));
    numkit_decimal_free(a);
    if (sign < 0) {
        numkit_decimal *minus = parse("-1"), *prev = z.value;
        z = numkit_decimal_mul(minus, prev, p, mode(r));
        numkit_decimal_free(prev);
        numkit_decimal_free(minus);
    }
    /* For faithful rounding choose the smaller magnitude, including
     * just below the smallest normal where rounding up hides underflow. */
    return finish_scaled(x, z, r == MPFR_RNDF ? MPFR_RNDZ : r, adjust);
}
int mpfr_exp(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_one(x, y->_mpfr_sign, r);
    return exp_scaled(x, y, r, 0, 1);
}

int mpfr_atan2(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    __mpfr_struct a = *y, b = *w;
    if (mpfr_regular_p(y) && mpfr_regular_p(w)) {
        long gap = a._mpfr_exp - b._mpfr_exp;
        long guard = x->_mpfr_prec + y->_mpfr_prec + w->_mpfr_prec + 32;
        if (gap < -guard / 2 && !mpfr_signbit(w)) {
            /* The relative correction is below t^2, where
             * |t| < 2^(gap+1). With guard covering both significands
             * and the output, it can only matter at an exact boundary. */
            mpfr_t t;
            mpfr_init2(t, guard);
            mpfr_flags_t saved = flags;
            int inexact = mpfr_div(t, y, w, MPFR_RNDN);
            int value;
            if (!mpfr_regular_p(t) || inexact) {
                flags = saved;
                value = mpfr_div(x, y, w, r);
            } else value = near_value(x, t, -t->_mpfr_sign, r);
            mpfr_clear(t);
            return value;
        }
        align_pair(&a, &b, guard);
    } else {
        normalized(&a);
        normalized(&b);
    }
    numkit_decimal *left = decimal(&a), *right = decimal(&b);
    uint32_t p = unary_work(x, y->_mpfr_prec > w->_mpfr_prec ? y : w);
    numkit_decimal_result z = numkit_decimal_atan2(left, right, p, mode(r));
    numkit_decimal_free(left);
    numkit_decimal_free(right);
    return finish(x, z, r);
}

typedef numkit_decimal_result (*decimal_unary)(const numkit_decimal *, uint32_t, int32_t);

static int unary(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, uint32_t p, decimal_unary op) {
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = op(a, p, mode(r));
    numkit_decimal_free(a);
    return finish(x, z, r);
}

/* The hybrid suite keeps the upstream algorithms as consumers of the
 * arithmetic kernels. Standalone builds can only call numkit. */
#ifndef NUMKIT_MPFR_KERNELS
int mpfr_gamma(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) {
        /* Γ(y) = 1/y - Euler + O(y). The correction is too small to
         * affect rounding unless the reciprocal is itself dyadic. */
        if (mpfr_min_prec(y) == 1) {
            __mpfr_struct reciprocal = *y;
            reciprocal._mpfr_exp = 2 - y->_mpfr_exp;
            return near_value(x, &reciprocal, -1, r);
        }
        return mpfr_ui_div(x, 1, y, r);
    }
#ifdef NUMKIT_MPFR_STANDALONE
    if (mpfr_regular_p(y) && y->_mpfr_exp > 55) {
        if (y->_mpfr_sign < 0 && mpfr_integer_p(y)) {
            mpfr_set_nan(x);
            return 0;
        }
        /* For y >= 2^60 even the product of the top half of the
         * factorial overflows MPFR's widest exponent range. */
        if (y->_mpfr_sign > 0 && y->_mpfr_exp > 60)
            return mpfr_overflow(x, r, 1);
        /* Near 2^56, log10|Γ(y)| can exceed Decimal's 10^18 exponent
         * limit yet still fit MPFR. Allow guard bits for the large
         * shift during exp reduction. */
        struct environment saved = widen();
        int sign;
        mpfr_t exponent;
        mpfr_init2(exponent, x->_mpfr_prec + 128);
        mpfr_lgamma(exponent, &sign, y, MPFR_RNDN);
        restore(saved);
        int t = exp_scaled(x, exponent, r, 0, sign);
        mpfr_clear(exponent);
        return t;
    }
#endif
    return unary(x, y, r, unary_work(x, y), numkit_decimal_gamma);
}
int mpfr_zeta(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    /* Only shortcut arguments outside the dyadic conversion range. */
    if (mpfr_regular_p(y)) {
        if (y->_mpfr_exp < MIN_DYADIC_SHIFT && tiny(x, y)) {
            /* ζ(0) = −1/2 and ζ'(0) = −ln(2π)/2. */
            mpfr_t half;
            mpfr_init2(half, 2);
            EXACT_OPERAND(mpfr_set_si_2exp(half, -1, -1, MPFR_RNDN));
            int t = near_value(x, half, -y->_mpfr_sign, r);
            mpfr_clear(half);
            return t;
        }
        if (y->_mpfr_exp > MAX_DYADIC_SHIFT + y->_mpfr_prec) {
            /* A positive input rounds near 1. A negative input must
             * be an even integer. */
            if (y->_mpfr_sign > 0) return near_one(x, 1, r);
            mpfr_set_zero(x, 1);
            return 0;
        }
    }
    /* Rust reduces the exact input before rounding. Request guard
     * digits based on output precision. Keep tiny corrections on the
     * right side of −1/2 (near zero) and 1 (large positive inputs). */
    numkit_decimal *a = decimal(y);
    int guard_mode = y->_mpfr_sign > 0 ? NUMKIT_ROUNDING_UP : NUMKIT_ROUNDING_DOWN;
    numkit_decimal_result z = numkit_decimal_zeta(a, work(x), guard_mode);
    numkit_decimal_free(a);
    return finish(x, z, r);
}
#endif

int mpfr_sin(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny_cubic(x, y)) return near_value(x, y, -y->_mpfr_sign, r);
    return unary(x, y, r, unary_work(x, y), numkit_decimal_sin);
}
int mpfr_cos(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    /* 1 - cos(y) < y^2 / 2, below half the spacing just below 1. */
    if (mpfr_regular_p(y) && y->_mpfr_exp <= -(x->_mpfr_prec + 1) / 2)
        return near_one(x, -1, r);
    return unary(x, y, r, unary_work(x, y), numkit_decimal_cos);
}

/* Align to a common binary scale and delegate quotient selection and
 * remainder arithmetic to Decimal. A scaled denominator times 2^k is
 * enough to retain k low quotient bits (one bit for ties to even). */
static int scaled_remainder(mpfr_ptr x, long *q, mpfr_srcptr y, mpfr_srcptr w,
                            mpfr_rnd_t r, int nearest) {
    if (q) *q = 0;
    if (mpfr_nan_p(y) || mpfr_nan_p(w) || mpfr_inf_p(y) || mpfr_zero_p(w)) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_zero_p(y) || mpfr_inf_p(w) || y->_mpfr_exp < w->_mpfr_exp - nearest)
        return mpfr_set(x, y, r);
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    long e = unpack(n, y), shift = unpack(d, w);
    if (e < shift) {
        mpz_mul_2exp(d, d, shift - e);
        shift = e;
    } else {
        unsigned long gap = (unsigned long)e - (unsigned long)shift;
        if (gap > (unsigned long)w->_mpfr_prec) {
            mpz_t power, modulus;
            mpz_init_set_ui(power, 2);
            mpz_init(modulus);
            mpz_mul_2exp(modulus, d, q ? sizeof(long) * CHAR_BIT - 1 : 1);
            mpz_powm_ui(power, power, gap, modulus);
            mpz_mul(n, n, power);
            mpz_clears(power, modulus, NULL);
        } else mpz_mul_2exp(n, n, gap);
    }
    int sign = y->_mpfr_sign;
    numkit_decimal *a = integer(n), *b = integer(d);
    numkit_decimal_result z = nearest
        ? numkit_decimal_rem_near(a, b, NUMKIT_MAX_PRECISION, mode(r))
        : numkit_decimal_rem(a, b, NUMKIT_MAX_PRECISION, mode(r));
    if (q) {
        /* (a - remainder)/b is an exact integer with at most prec(y)
         * plus one word of bits after the scale reduction above. */
        numkit_decimal_result multiple = numkit_decimal_sub(a, z.value, NUMKIT_MAX_PRECISION, mode(r));
        numkit_decimal_result quotient = numkit_decimal_div(multiple.value, b, work(y) + 64, mode(r));
        if (quotient.flags & NUMKIT_STATUS_INEXACT || ratio(n, d, quotient.value) || mpz_cmp_ui(d, 1))
            unsupported("integer remainder quotient");
        *q = (long)(mpz_get_ui(n) & LONG_MAX) * sign * w->_mpfr_sign;
        numkit_decimal_free(multiple.value);
        numkit_decimal_free(quotient.value);
    }
    mpz_clears(n, d, NULL);
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    /* The signed remainder above used |y|. Reflect the final rounding for y < 0. */
    if (sign < 0) {
        if (r == MPFR_RNDU) r = MPFR_RNDD;
        else if (r == MPFR_RNDD) r = MPFR_RNDU;
    }
    int t = finish_scaled(x, z, r, shift);
    x->_mpfr_sign *= sign;
    return sign * t;
}

int mpfr_fmod(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    return scaled_remainder(x, NULL, y, w, r, 0);
}

int mpfr_pow(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    if (mpfr_zero_p(w) || (!mpfr_nan_p(y) && mpfr_cmp_ui(y, 1) == 0))
        return mpfr_set_ui(x, 1, r);
    if (mpfr_nan_p(y) || mpfr_nan_p(w)) {
        mpfr_set_nan(x);
        return 0;
    }
    __mpfr_struct base = *y;
    base._mpfr_sign = 1;
    int cmp = mpfr_cmp_ui(&base, 1);
    if (mpfr_inf_p(w)) {
        if (!cmp) return mpfr_set_ui(x, 1, r);
        if (cmp * w->_mpfr_sign > 0) mpfr_set_inf(x, 1);
        else mpfr_set_zero(x, 1);
        return 0;
    }
    int sign = mpfr_signbit(y) && w->_mpfr_exp == mpfr_min_prec(w) ? -1 : 1;
    if (mpfr_zero_p(y) || mpfr_inf_p(y)) {
        if (mpfr_zero_p(y) && mpfr_signbit(w)) flags |= MPFR_FLAGS_DIVBY0;
        if (mpfr_zero_p(y) == mpfr_signbit(w)) mpfr_set_inf(x, sign);
        else mpfr_set_zero(x, sign);
        return 0;
    }
    int integral = mpfr_integer_p(w);
    if (mpfr_signbit(y) && !integral) {
        mpfr_set_nan(x);
        return 0;
    }
    if (!cmp) return mpfr_set_si(x, sign, r);

    long shift = 0;
    int power_two = mpfr_min_prec(y) == 1;
    if (integral && (power_two || w->_mpfr_exp <= 16)) {
        /* Keep the scale exact for integral powers. An overflowing
         * product is far outside MPFR's range even after normalization. */
        if (w->_mpfr_exp > 63 ||
            __builtin_mul_overflow(y->_mpfr_exp - 1, mpfr_get_si(w, MPFR_RNDN), &shift)) {
            int overflow = cmp * w->_mpfr_sign > 0;
            return extreme(x, sign, overflow, (overflow && r == MPFR_RNDN) || away(sign, r));
        }
        if (power_two) return mpfr_set_si_2exp(x, sign, shift, r);
        base._mpfr_exp = 1;
    } else if (power_two || labs(y->_mpfr_exp) > 1024 || w->_mpfr_exp > 11 || tiny(x, w)) {
        /* For fractional exponents the direct path bounds log10 of
         * the result by 1025 * 2^11 * log10(2), below ratio's limit.
         * A finite exponent can overflow the temporary product even
         * before exp. Preserve the distinction from an infinite input. */
        mpfr_t exponent;
        struct environment saved = widen();
        if (power_two) {
            /* (2^k)^w = 2^(k*w). Preserve exact fractional powers
             * such as square roots of 4^k before binary rounding. */
            mpfr_init2(exponent, w->_mpfr_prec + 64);
            mpfr_mul_si(exponent, w, y->_mpfr_exp - 1, MPFR_RNDN);
        } else {
            /* Carry the widest significand through log and multiply.
             * An in-range exp argument costs at most 62 bits during
             * reduction by ln(2). Guard beyond that without summing
             * the precisions and doubling the dyadic expansion. */
            mpfr_prec_t p = x->_mpfr_prec;
            if (y->_mpfr_prec > p) p = y->_mpfr_prec;
            if (w->_mpfr_prec > p) p = w->_mpfr_prec;
            mpfr_init2(exponent, p + 128);
            mpfr_log(exponent, &base, MPFR_RNDN);
            mpfr_mul(exponent, exponent, w, MPFR_RNDN);
        }
        restore(saved);
        int t;
        if (mpfr_inf_p(exponent)) {
            int overflow = !mpfr_signbit(exponent);
            t = extreme(x, sign, overflow, (overflow && r == MPFR_RNDN) || away(sign, r));
        } else if (mpfr_zero_p(exponent) || tiny(x, exponent))
            t = near_one(x, exponent->_mpfr_sign, r);
        else if (power_two) t = mpfr_exp2(x, exponent, r);
        else t = exp_scaled(x, exponent, r, 0, sign);
        mpfr_clear(exponent);
        return t;
    }
    base._mpfr_sign = y->_mpfr_sign;
    numkit_decimal *a = decimal(&base), *b = decimal(w);
    uint32_t p = 2 * x->_mpfr_prec + 32;
    if (p < unary_work(y, w)) p = unary_work(y, w);
    numkit_decimal_result z = numkit_decimal_pow(a, b, p, mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    return finish_scaled(x, z, r, shift);
}

int mpfr_sqr(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_mul(x, y, y, r); }

/* Normalize each product, then put the common binary exponent back
 * after the fused addition. The precision of each product bounds how
 * far away a sticky contribution can affect a rounding decision. */
static long scale_products(__mpfr_struct *a, __mpfr_struct *b, __mpfr_struct *c,
                           __mpfr_struct *d, long p) {
    long lhs = normalized(a) + normalized(b);
    long rhs = normalized(c) + (d ? normalized(d) : 0);
    int l = mpfr_regular_p(a) && mpfr_regular_p(b);
    int h = mpfr_regular_p(c) && (!d || mpfr_regular_p(d));
    long shift = !l || (h && rhs > lhs) ? rhs : lhs;
    long bits = a->_mpfr_prec + b->_mpfr_prec;
    long other = c->_mpfr_prec + (d ? d->_mpfr_prec : 0);
    if (other > bits) bits = other;
    if (p > bits) bits = p;
    if (l) a->_mpfr_exp = lhs - shift < -bits - 6 ? -bits - 6 : lhs - shift;
    if (h) c->_mpfr_exp = rhs - shift < -bits - 6 ? -bits - 6 : rhs - shift;
    return shift;
}

int mpfr_fma(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_srcptr u, mpfr_rnd_t r) {
    __mpfr_struct left = *y, right = *w, addend = *u;
    long shift = scale_products(&left, &right, &addend, NULL, x->_mpfr_prec);
    numkit_decimal *a = decimal(&left), *b = decimal(&right), *c = decimal(&addend);
    numkit_decimal_result z = numkit_decimal_fma(a, b, c, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    numkit_decimal_free(c);
    return finish_scaled(x, z, r, shift);
}

int mpfr_sin_cos(mpfr_ptr s, mpfr_ptr c, mpfr_srcptr y, mpfr_rnd_t r) {
    /* MPFR's paired fast path uses truncation and returns zero for
     * faithful rounding, where the ternary result is unspecified. */
    int faithful = r == MPFR_RNDF && mpfr_regular_p(y);
    if (faithful) r = MPFR_RNDZ;
    mpfr_t tmp;
    mpfr_init2(tmp, s->_mpfr_prec);
    int a = mpfr_sin(tmp, y, r);
    int b = mpfr_cos(c, y, r);
    mpfr_set(s, tmp, MPFR_RNDN);
    mpfr_clear(tmp);
    return faithful ? 0 : (a < 0 ? 2 : a) + 4 * (b < 0 ? 2 : b);
}

int mpfr_sqrt_ui(mpfr_ptr x, unsigned long y, mpfr_rnd_t r) {
    mpfr_t tmp;
    mpfr_init2(tmp, 64);
    EXACT_OPERAND(mpfr_set_ui(tmp, y, MPFR_RNDN));
    int t = mpfr_sqrt(x, tmp, r);
    mpfr_clear(tmp);
    return t;
}

#define MIX(op, name, type, digits) MIX_IMPL(op, name, type, digits, 0)
#define MIX_IMPL(op, name, type, digits, identity) \
    int mpfr_##op##_##name(mpfr_ptr x, mpfr_srcptr y, type v, mpfr_rnd_t r) { \
        if (identity) return mpfr_set(x, y, r); \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        EXACT_OPERAND(mpfr_set_##name(tmp, v, MPFR_RNDN)); \
        int t = mpfr_##op(x, y, tmp, r); \
        mpfr_clear(tmp); \
        return t; \
    }
#define LEFT(op, name, type, digits, negate) \
    int mpfr_##name##_##op(mpfr_ptr x, type v, mpfr_srcptr y, mpfr_rnd_t r) { \
        if (negate) return mpfr_neg(x, y, r); \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        EXACT_OPERAND(mpfr_set_##name(tmp, v, MPFR_RNDN)); \
        int t = mpfr_##op(x, tmp, y, r); \
        mpfr_clear(tmp); \
        return t; \
    }
#define MIXED(name, type, digits, zero) \
    MIX_IMPL(add, name, type, digits, zero) \
    MIX_IMPL(sub, name, type, digits, zero) \
    MIX(mul, name, type, digits) \
    MIX(div, name, type, digits) \
    LEFT(sub, name, type, digits, zero)

/* Adding or subtracting integer zero preserves even negative zero.
 * Floating-point zero instead participates in the usual sign rules. */
MIXED(si, long, 64, v == 0)
MIXED(ui, unsigned long, 64, v == 0)
MIXED(d, double, 53, 0)
MIXED(z, mpz_srcptr, (long)mpz_sizeinbase(v, 2), !mpz_sgn(v))
LEFT(div, si, long, 64, 0)
LEFT(div, ui, unsigned long, 64, 0)
LEFT(div, d, double, 53, 0)
MIX(pow, ui, unsigned long, 64)
MIX(pow, si, long, 64)
MIX(pow, z, mpz_srcptr, (long)mpz_sizeinbase(v, 2))

#ifdef NUMKIT_MPFR_STANDALONE
LEFT(pow, ui, unsigned long, 64, 0)

static int from_ulong(mpfr_ptr x, unsigned long n, mpfr_rnd_t r,
                      int (*op)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t)) {
    mpfr_t a;
    mpfr_init2(a, 64);
    EXACT_OPERAND(mpfr_set_ui(a, n, MPFR_RNDN));
    int t = op(x, a, r);
    mpfr_clear(a);
    return t;
}
int mpfr_log_ui(mpfr_ptr x, unsigned long n, mpfr_rnd_t r) {
    /* Match the faithful truncation used by mpfr_set4. */
    return from_ulong(x, n, r == MPFR_RNDF ? MPFR_RNDZ : r, mpfr_log);
}
int mpfr_zeta_ui(mpfr_ptr x, unsigned long n, mpfr_rnd_t r) {
    return from_ulong(x, n, r, mpfr_zeta);
}
int mpfr_ui_pow_ui(mpfr_ptr x, unsigned long a, unsigned long b, mpfr_rnd_t r) {
    mpfr_t exponent;
    mpfr_init2(exponent, 64);
    EXACT_OPERAND(mpfr_set_ui(exponent, b, MPFR_RNDN));
    int t = mpfr_ui_pow(x, a, exponent, r);
    mpfr_clear(exponent);
    return t;
}
int mpfr_exp10(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    return mpfr_ui_pow(x, 10, y, r);
}
#endif

/* Match MPFR's seeded stream. Draw the exponent in bytes, then draw
 * the p-1 bits below the leading one and a separate rounding bit.
 * Always consume that bit, even for directed rounding or underflow. */
int mpfr_urandom(mpfr_ptr x, gmp_randstate_t state, mpfr_rnd_t r) {
    long e = 0;
    unsigned long byte;
    while (!(byte = gmp_urandomb_ui(state, 8))) e -= 8;
    while (byte < 128) { byte *= 2; --e; }

    mpz_t m;
    mpz_init(m);
    long p = x->_mpfr_prec;
    if (p > 1) mpz_urandomb(m, state, p - 1);
    mpz_setbit(m, p - 1);
    /* The remaining tail of a uniform real is nonzero almost surely.
     * Put a sticky bit below the guard so rounding never sees a tie. */
    mpz_mul_2exp(m, m, 2);
    mpz_add_ui(m, m, 1 + 2 * gmp_urandomb_ui(state, 1));
    /* MPFR's faithful choice truncates in range and rounds up when
     * the exponent is outside the representable range. */
    int t;
    if (r == MPFR_RNDF && (e < emin || e > emax))
        t = extreme(x, 1, e > emax, 1);
    else
        t = store_integer(x, m, e - p - 2, 1, r == MPFR_RNDF ? MPFR_RNDZ : r);
    mpz_clear(m);
    return t;
}

static int fits_integer(mpfr_srcptr x, mpfr_rnd_t r, int (*check)(mpz_srcptr)) {
    if (!mpfr_number_p(x) || x->_mpfr_exp > 64) return 0;
    mpz_t z;
    mpz_init(z);
    mpfr_flags_t saved = flags;
    mpfr_get_z(z, x, r);
    flags = saved;
    int ok = check(z);
    mpz_clear(z);
    return ok;
}
static int fits(mpfr_srcptr x, mpfr_rnd_t r, int uns) {
    return fits_integer(x, r, uns ? mpz_fits_ulong_p : mpz_fits_slong_p);
}
#define FITS(type) \
    int mpfr_fits_##type##_p(mpfr_srcptr x, mpfr_rnd_t r) { \
        return fits_integer(x, r, mpz_fits_##type##_p); \
    }
FITS(uint)
FITS(sint)
FITS(ushort)
FITS(sshort)
int mpfr_fits_ulong_p(mpfr_srcptr x, mpfr_rnd_t r) { return fits(x, r, 1); }
int mpfr_fits_slong_p(mpfr_srcptr x, mpfr_rnd_t r) { return fits(x, r, 0); }
int mpfr_fits_uintmax_p(mpfr_srcptr x, mpfr_rnd_t r) { return fits(x, r, 1); }
int mpfr_fits_intmax_p(mpfr_srcptr x, mpfr_rnd_t r) { return fits(x, r, 0); }

unsigned long mpfr_get_ui(mpfr_srcptr x, mpfr_rnd_t r) {
    if (!fits(x, r, 1)) {
        flags |= MPFR_FLAGS_ERANGE;
        return mpfr_nan_p(x) || mpfr_signbit(x) ? 0 : ULONG_MAX;
    }
    mpz_t z;
    mpz_init(z);
    mpfr_get_z(z, x, r);
    unsigned long value = mpz_get_ui(z);
    mpz_clear(z);
    return value;
}

long mpfr_get_si(mpfr_srcptr x, mpfr_rnd_t r) {
    if (!fits(x, r, 0)) {
        flags |= MPFR_FLAGS_ERANGE;
        return mpfr_nan_p(x) ? 0 : mpfr_signbit(x) ? LONG_MIN : LONG_MAX;
    }
    mpz_t z;
    mpz_init(z);
    mpfr_get_z(z, x, r);
    long value = mpz_get_si(z);
    mpz_clear(z);
    return value;
}

uintmax_t mpfr_get_uj(mpfr_srcptr x, mpfr_rnd_t r) { return mpfr_get_ui(x, r); }
intmax_t mpfr_get_sj(mpfr_srcptr x, mpfr_rnd_t r) { return mpfr_get_si(x, r); }
int mpfr_set_uj(mpfr_ptr x, uintmax_t y, mpfr_rnd_t r) { return mpfr_set_ui(x, y, r); }
int mpfr_set_sj(mpfr_ptr x, intmax_t y, mpfr_rnd_t r) { return mpfr_set_si(x, y, r); }

int mpfr_set_f(mpfr_ptr x, mpf_srcptr y, mpfr_rnd_t r) {
    /* An mpf can have a limb exponent far too large to materialize as
     * a rational. Keep its scale separate from the integer significand. */
    size_t count = mpf_size(y);
    if (!count) {
        mpfr_set_zero(x, 1);
        return 0;
    }
    long shift;
    if (__builtin_sub_overflow(y->_mp_exp, (long)count, &shift) ||
        __builtin_mul_overflow(shift, (long)GMP_NUMB_BITS, &shift))
        shift = y->_mp_exp > 0 ? LONG_MAX : LONG_MIN;
    mpz_t m;
    mpz_init(m);
    mpz_import(m, count, -1, sizeof(mp_limb_t), 0, 0, y->_mp_d);
    int t = store_integer(x, m, shift, mpf_sgn(y), r);
    mpz_clear(m);
    return t;
}

#ifdef NUMKIT_MPFR_STANDALONE
int mpfr_cmp_f(mpfr_srcptr x, mpf_srcptr y) {
    if (!mpfr_number_p(x)) return mpfr_sgn(x);
    if (!mpf_sgn(y) || mpfr_zero_p(x)) return mpf_sgn(y) ? -mpf_sgn(y) : mpfr_sgn(x);
    struct environment saved = widen();
    emin = -EXP_LIMIT;
    emax = EXP_LIMIT;
    mpfr_t tmp;
    mpfr_init2(tmp, mpf_size(y) * GMP_NUMB_BITS);
    mpfr_set_f(tmp, y, MPFR_RNDN);
    restore(saved);
    int cmp = mpfr_cmp(x, tmp);
    mpfr_clear(tmp);
    return cmp;
}
#endif

int mpfr_set_ld(mpfr_ptr x, long double y, mpfr_rnd_t r) {
    if (!isfinite(y) || !y) return mpfr_set_d(x, (double)y, r);
    int e;
    long double f = frexpl(fabsl(y), &e);
    mpz_t m;
    mpz_init(m);
    for (int i = 0; i < LDBL_MANT_DIG; ++i) {
        f *= 2;
        mpz_mul_2exp(m, m, 1);
        if (f >= 1) {
            mpz_add_ui(m, m, 1);
            f--;
        }
    }
    int t = store_integer(x, m, e - LDBL_MANT_DIG, signbit(y) ? -1 : 1, r);
    mpz_clear(m);
    return t;
}

long double mpfr_get_ld(mpfr_srcptr x, mpfr_rnd_t r) {
    if (!mpfr_regular_p(x)) return mpfr_get_d(x, r);
    int sign = x->_mpfr_sign;
    long e = x->_mpfr_exp;
    int outward = away(sign, r);
    if (e > LDBL_MAX_EXP)
        return sign * (outward || r == MPFR_RNDN ? HUGE_VALL : LDBL_MAX);
    if (e < LDBL_MIN_EXP - LDBL_MANT_DIG)
        return sign * (outward ? LDBL_TRUE_MIN : 0.0L);
    /* Round directly to the subnormal grid to avoid a second rounding
     * in ldexpl. Reassemble at most LDBL_MANT_DIG bits exactly. */
    long step = (e < LDBL_MIN_EXP ? LDBL_MIN_EXP : e) - LDBL_MANT_DIG;
    mpz_t m, d;
    mpz_inits(m, d, NULL);
    long shift = unpack(m, x) - step;
    if (shift < 0) {
        mpz_setbit(d, -shift);
        quotient(m, d, sign < 0, r, 0);
    } else mpz_mul_2exp(m, m, shift);
    long double value = 0;
    for (size_t i = mpz_size(m); i; --i)
        value = ldexpl(value, GMP_NUMB_BITS) + mpz_getlimbn(m, i - 1);
    mpz_clears(m, d, NULL);
    return sign * ldexpl(value, (int)step);
}

int mpfr_cmp_ld(mpfr_srcptr x, long double y) {
    mpfr_t t;
    mpfr_init2(t, LDBL_MANT_DIG);
    EXACT_OPERAND(mpfr_set_ld(t, y, MPFR_RNDN));
    int cmp = mpfr_cmp(x, t);
    mpfr_clear(t);
    return cmp;
}

/* Round once to an integral value representable at the target precision.
 * If the destination is narrow, rounding to units first can introduce
 * a false binary midpoint. MPFR_RNDNA is special to mpfr_round. */
int mpfr_rint(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (!mpfr_regular_p(y)) return mpfr_set(x, y, r);
    int sign = y->_mpfr_sign;
    int integral = mpfr_integer_p(y);
    long step = y->_mpfr_exp > x->_mpfr_prec ? y->_mpfr_exp - x->_mpfr_prec : 0;
    mpz_t n;
    mpz_init(n);
    long bits = step - unpack(n, y);
    int t = 0;
    if (bits > 0) {
        if (bits > y->_mpfr_prec + 1) bits = y->_mpfr_prec + 1;
        if (r == MPFR_RNDNA)
            r = mpz_scan1(n, 0) == (unsigned long)(bits - 1) ? MPFR_RNDA : MPFR_RNDN;
        mpz_t d;
        mpz_init(d);
        mpz_setbit(d, bits);
        t = quotient(n, d, sign < 0, r, 0);
        mpz_clear(d);
    } else step -= bits;
    int range = store_integer(x, n, step, sign, r);
    mpz_clear(n);
    /* mpfr_rint encodes a fractional source with magnitude two, even
     * when overflow or underflow determines the final direction. */
    if (range) t = range;
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return integral ? t : 2 * t;
}
int mpfr_round(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDNA); }
int mpfr_floor(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDD); }
int mpfr_ceil(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDU); }
int mpfr_trunc(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDZ); }

/* For a non-power-of-two base, find the smallest k with base^k > 2^p.
 * A floating-point estimate alone can miss by one near integer ratios. */
static int power_above(unsigned base, unsigned long k, long p) {
    mpz_t lo, hi;
    mpz_inits(lo, hi, NULL);
    int above;
    for (long bits = 128;; bits *= 2) {
        __int128 shift = power_bounds(lo, hi, base, k, bits);
        above = shift + mpz_sizeinbase(lo, 2) > p;
        if (above || shift + mpz_sizeinbase(hi, 2) <= p) break;
    }
    mpz_clears(lo, hi, NULL);
    return above;
}

size_t mpfr_get_str_ndigits(int base, mpfr_prec_t p) {
    if (base <= -2 && base >= -36) base = -base;
    if (base < 2 || base > 62) unsupported("output radix");
    if (!(base & (base - 1))) {
        unsigned bits = __builtin_ctz((unsigned)base);
        return 1 + ((size_t)p + bits - 2) / bits;
    }
    size_t k = (size_t)ceill(p / log2l(base));
    while (!power_above(base, k, p)) ++k;
    while (power_above(base, k - 1, p)) --k;
    return 1 + k;
}

void mpfr_free_str(char *s) {
    /* MPFR callers can also supply strings returned by mpf_get_str. */
    if (!s) return;
    void (*release)(void *, size_t);
    mp_get_memory_functions(NULL, NULL, &release);
    release(s, strlen(s) + 1);
}

/* Scale x by base^-e, correct the estimated exponent, and round to an
 * integer with the requested digit count. scale * 2^shift bounds base^|e|. */
static int output_digits(mpz_ptr n, mpfr_srcptr x, long *e, unsigned base,
                         mpz_srcptr power, mpz_srcptr scale, __int128 shift,
                         mpfr_rnd_t r) {
    mpz_t d, tmp;
    mpz_inits(d, tmp, NULL);
    long binary = unpack(n, x);
    if (*e < 0) {
        mpz_mul(n, n, scale);
        mpz_set_ui(d, 1);
        binary += shift;
    } else {
        mpz_set(d, scale);
        binary -= shift;
    }
    if (binary < 0) mpz_mul_2exp(d, d, -binary);
    else mpz_mul_2exp(n, n, binary);
    while (mpz_cmp(n, d) >= 0) { ++*e; mpz_mul_ui(d, d, base); }
    mpz_mul_ui(tmp, n, base);
    while (mpz_cmp(tmp, d) < 0) {
        --*e;
        mpz_set(n, tmp);
        mpz_mul_ui(tmp, n, base);
    }
    mpz_mul(n, n, power);
    int t = quotient(n, d, mpfr_signbit(x), r, 0);
    if (mpz_cmp(n, power) == 0) {
        ++*e;
        mpz_divexact_ui(n, n, base);
    }
    mpz_clears(d, tmp, NULL);
    return t;
}

char *mpfr_get_str(char *buf, mpfr_exp_t *exp, int base, size_t digits,
                   mpfr_srcptr x, mpfr_rnd_t r) {
    int radix = base;
    if (base <= -2 && base >= -36) base = -base;
    if (base < 2 || base > 62) return NULL;
    if (!digits) digits = mpfr_get_str_ndigits(base, x->_mpfr_prec);
    if (digits > 1000000) unsupported("output length");
    if (!buf) {
        void *(*allocate)(size_t);
        mp_get_memory_functions(&allocate, NULL, NULL);
        size_t length = mpfr_number_p(x) ? digits : 5;
        buf = allocate(length + (mpfr_signbit(x) && !mpfr_nan_p(x)) + 1);
        if (!buf) abort();
    }
    char *out = buf;
    if (mpfr_signbit(x) && !mpfr_nan_p(x)) *out++ = '-';
    if (!mpfr_number_p(x)) {
        if (mpfr_nan_p(x)) flags |= MPFR_FLAGS_NAN;
        strcpy(out, mpfr_nan_p(x) ? "@NaN@" : "@Inf@");
        return buf;
    }
    if (mpfr_zero_p(x)) {
        *exp = 0;
        memset(out, '0', digits);
        out[digits] = 0;
        return buf;
    }
    mpz_t n, power, lo, hi, check;
    mpz_inits(n, power, lo, hi, check, NULL);
    mpz_ui_pow_ui(power, base, digits);
    long estimate = (long)floorl((x->_mpfr_exp - 1) / log2l(base)) + 1;
    long bits = x->_mpfr_prec + mpz_sizeinbase(power, 2) + 128;
    long e;
    int t;
    for (;; bits *= 2) {
        __int128 shift = power_bounds(lo, hi, base, labs(estimate), bits);
        long other = e = estimate;
        t = output_digits(n, x, &e, base, power, lo, shift, r);
        if (!mpz_cmp(lo, hi)) break;
        int u = output_digits(check, x, &other, base, power, hi, shift, r);
        if (u == t && other == e && !mpz_cmp(n, check)) break;
    }
    if (t) flags |= MPFR_FLAGS_INEXACT;
    mpz_get_str(out, radix, n);
    *exp = e;
    mpz_clears(n, power, lo, hi, check, NULL);
    return buf;
}

size_t mpfr_out_str(FILE *file, int base, size_t digits, mpfr_srcptr x, mpfr_rnd_t r) {
    if (!file) file = stdout;
    mpfr_exp_t e = 0;
    char *s = mpfr_get_str(NULL, &e, base, digits, x, r);
    if (!s) return 0;
    if (base < 0) base = -base;
    const char *v = s + (*s == '-');
    int count;
    if (!mpfr_number_p(x)) count = fprintf(file, "%s", s);
    else if (mpfr_zero_p(x)) count = fprintf(file, "%s0", *s == '-' ? "-" : "");
    else {
        count = fprintf(file, "%s%c.%s", *s == '-' ? "-" : "", *v, v + 1);
        if (e != 1 && count >= 0) {
            int more = fprintf(file, "%c%ld", base <= 10 ? 'e' : '@', e - 1);
            count = more < 0 ? -1 : count + more;
        }
    }
    mpfr_free_str(s);
    return count < 0 ? 0 : (size_t)count;
}

/* The two extremes of the error interval must round to the same
 * destination. Do not let this predicate raise arithmetic flags. */
int mpfr_can_round(mpfr_srcptr x, mpfr_exp_t err, mpfr_rnd_t from,
                   mpfr_rnd_t to, mpfr_prec_t p) {
    if (!mpfr_regular_p(x) || err <= 1 || err > 1000000) return 0;
    /* Faithful rounding does not determine the sign of the error. */
    if (from == MPFR_RNDF) from = MPFR_RNDN;
    long width = err > x->_mpfr_prec ? err : x->_mpfr_prec;
    mpz_t lo, hi, delta;
    mpz_inits(lo, hi, delta, NULL);
    mpfr_get_z_2exp(lo, x);
    mpz_mul_2exp(lo, lo, width - x->_mpfr_prec);
    mpz_set(hi, lo);
    mpz_setbit(delta, width - err);
    int up = from == MPFR_RNDU || (from == MPFR_RNDZ && mpfr_signbit(x)) ||
             (from == MPFR_RNDA && !mpfr_signbit(x));
    if (up || from == MPFR_RNDN) mpz_sub(lo, lo, delta);
    if (!up || from == MPFR_RNDN) mpz_add(hi, hi, delta);
    struct environment saved = widen();
    mpfr_t a, b;
    mpfr_init2(a, p);
    mpfr_init2(b, p);
    /* Discard the common power of two. Keeping the input exponent
     * could collapse both endpoints to zero or infinity. */
    mpfr_set_z(a, lo, to);
    mpfr_set_z(b, hi, to);
    int same = mpfr_equal_p(a, b);
    mpfr_clear(a);
    mpfr_clear(b);
    mpz_clears(lo, hi, delta, NULL);
    restore(saved);
    return same;
}

int mpfr_const_pi(mpfr_ptr x, mpfr_rnd_t r) {
    numkit_decimal *minus = parse("-1"), *zero = parse("0");
    numkit_decimal_result z = numkit_decimal_atan2(zero, minus, work(x), mode(r));
    numkit_decimal_free(zero);
    numkit_decimal_free(minus);
    return finish(x, z, r);
}

int mpfr_const_log2(mpfr_ptr x, mpfr_rnd_t r) {
    numkit_decimal *two = parse("2");
    numkit_decimal_result z = numkit_decimal_log(two, work(x), mode(r));
    numkit_decimal_free(two);
    return finish(x, z, r);
}

int mpfr_log1p(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_zero_p(y)) return mpfr_set(x, y, r);
    if (y->_mpfr_exp == 1 && mpfr_signbit(y) && mpfr_min_prec(y) == 1)
        return log_pole(x);
    if (tiny(x, y)) return near_value(x, y, -1, r);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10000) return mpfr_log(x, y, r);
    return unary(x, y, r, unary_work(x, y), numkit_decimal_log1p);
}

int mpfr_atan(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny_cubic(x, y)) return near_value(x, y, -y->_mpfr_sign, r);
    /* For extreme exponents, atan2 can keep the scale in the ratio. */
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10000) {
        mpfr_t one;
        mpfr_init2(one, 2);
        EXACT_OPERAND(mpfr_set_ui(one, 1, MPFR_RNDN));
        int t = mpfr_atan2(x, y, one, r);
        mpfr_clear(one);
        return t;
    }
    return unary(x, y, r, unary_work(x, y), numkit_decimal_atan);
}

int mpfr_tan(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny_cubic(x, y)) return near_value(x, y, y->_mpfr_sign, r);
    return unary(x, y, r, unary_work(x, y), numkit_decimal_tan);
}

int mpfr_hypot(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    if (mpfr_inf_p(y) || mpfr_inf_p(w)) {
        mpfr_set_inf(x, 1);
        return 0;
    }
    __mpfr_struct left = *y, right = *w;
    long shift = align_pair(&left, &right, x->_mpfr_prec);
    numkit_decimal *a = decimal(&left), *b = decimal(&right);
    numkit_decimal_result square = numkit_decimal_mul(b, b, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_result sum = numkit_decimal_fma(a, a, square.value, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_result z = numkit_decimal_sqrt(sum.value, 2 * x->_mpfr_prec + 32, mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    numkit_decimal_free(square.value);
    numkit_decimal_free(sum.value);
    return finish_scaled(x, z, r, shift);
}

static int products(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_srcptr u, mpfr_srcptr v,
                    mpfr_rnd_t r, int subtract) {
    __mpfr_struct lhs = *y, rhs = *w, other = *u, last;
    if (v) last = *v;
    long shift = scale_products(&lhs, &rhs, &other, v ? &last : NULL, x->_mpfr_prec);
    numkit_decimal *a = decimal(&lhs), *b = decimal(&rhs), *c = decimal(&other);
    numkit_decimal *d = v ? decimal(&last) : parse("1");
    numkit_decimal_result first = numkit_decimal_mul(a, b, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_result second = numkit_decimal_mul(c, d, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_result z = (subtract ? numkit_decimal_sub : numkit_decimal_add)(
        first.value, second.value, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    numkit_decimal_free(c);
    numkit_decimal_free(d);
    numkit_decimal_free(first.value);
    numkit_decimal_free(second.value);
    return finish_scaled(x, z, r, shift);
}

int mpfr_fms(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr c, mpfr_rnd_t r) {
    return products(x, a, b, c, NULL, r, 1);
}
int mpfr_fmma(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr c, mpfr_srcptr d,
              mpfr_rnd_t r) {
    return products(x, a, b, c, d, r, 0);
}
int mpfr_fmms(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr c, mpfr_srcptr d,
              mpfr_rnd_t r) {
    return products(x, a, b, c, d, r, 1);
}
/* Sum exact integers in units of 2^low, without expanding each
 * individual input into a possibly very long decimal fraction. */
static numkit_decimal_result sum_block(const mpfr_ptr *a, unsigned long count,
                                       long low, mpfr_rnd_t r) {
    mpz_t m;
    mpz_init(m);
    numkit_decimal_result sum = {NULL, 0};
    for (unsigned long i = 0; i < count; ++i) {
        if (mpfr_zero_p(a[i])) continue;
        unsigned long shift = (unsigned long)unpack(m, a[i]) - (unsigned long)low;
        if (shift > 1000000) unsupported("sum block expansion");
        mpz_mul_2exp(m, m, shift);
        if (mpfr_signbit(a[i])) mpz_neg(m, m);
        numkit_decimal *v = integer(m), *prev = sum.value;
        if (!prev) { sum.value = v; continue; }
        sum = numkit_decimal_add(prev, v, NUMKIT_MAX_PRECISION, mode(r));
        numkit_decimal_free(v);
        numkit_decimal_free(prev);
    }
    mpz_clear(m);
    return sum;
}

static int larger_exponent_first(const void *ap, const void *bp) {
    mpfr_srcptr a = *(const mpfr_ptr *)ap, b = *(const mpfr_ptr *)bp;
    return (a->_mpfr_exp < b->_mpfr_exp) - (a->_mpfr_exp > b->_mpfr_exp);
}

int mpfr_sum(mpfr_ptr x, const mpfr_ptr *a, unsigned long count, mpfr_rnd_t r) {
    if (!count) { mpfr_set_zero(x, 1); return 0; }
    if (count == 1) return mpfr_set(x, a[0], r);
    if (count == 2) return mpfr_add(x, a[0], a[1], r);
    /* Away from zero is faithful and matches MPFR's selection of the
     * minimum nonzero magnitude on faithful underflow. */
    if (r == MPFR_RNDF) r = MPFR_RNDA;
    long low = LONG_MAX, high = LONG_MIN;
    int inf = 0, zero = a[0]->_mpfr_sign;
    for (unsigned long i = 0; i < count; ++i) {
        mpfr_srcptr v = a[i];
        if (mpfr_nan_p(v) || (mpfr_inf_p(v) && inf && inf != v->_mpfr_sign)) {
            mpfr_set_nan(x);
            return 0;
        }
        if (mpfr_inf_p(v)) inf = v->_mpfr_sign;
        else if (mpfr_zero_p(v)) {
            if (zero != v->_mpfr_sign) zero = r == MPFR_RNDD ? -1 : 1;
        } else {
            long e = v->_mpfr_exp - v->_mpfr_prec;
            if (e < low) low = e;
            if (v->_mpfr_exp > high) high = v->_mpfr_exp;
        }
    }
    if (inf) { mpfr_set_inf(x, inf); return 0; }
    if (low == LONG_MAX) { mpfr_set_zero(x, zero); return 0; }
    if ((unsigned long)high - (unsigned long)low <= 100000)
        return finish_scaled(x, sum_block(a, count, low, r), r, low);

    /* Sparse inputs can be billions of bits apart. Split only across
     * gaps so wide that even 2^64 terms below the gap cannot change
     * the first nonzero block except to resolve a rounding boundary. */
    mpfr_ptr *sorted = calloc(count, sizeof *sorted);
    if (!sorted) abort();
    unsigned long n = 0;
    for (unsigned long i = 0; i < count; ++i)
        if (mpfr_regular_p(a[i])) sorted[n++] = a[i];
    qsort(sorted, n, sizeof *sorted, larger_exponent_first);
    numkit_decimal_result leading = {NULL, 0};
    for (unsigned long i = 0; i < n; ) {
        unsigned long start = i;
        long bottom = LONG_MAX;
        do {
            long e = sorted[i]->_mpfr_exp - sorted[i]->_mpfr_prec;
            if (e < bottom) bottom = e;
            ++i;
        } while (i < n && sorted[i]->_mpfr_exp >= bottom - x->_mpfr_prec - 67);
        numkit_decimal_result block = sum_block(sorted + start, i - start, bottom, r);
        int cls = numkit_decimal_class(block.value);
        if (cls == NUMKIT_CLASS_POSITIVE_ZERO || cls == NUMKIT_CLASS_NEGATIVE_ZERO) {
            numkit_decimal_free(block.value);
        } else if (!leading.value) {
            leading = block;
            low = bottom;
        } else {
            mpz_t one;
            mpz_init_set_ui(one, 1);
            numkit_decimal *tail = dyadic(one, -x->_mpfr_prec - 3,
                                         numkit_decimal_is_negative(block.value));
            mpz_clear(one);
            numkit_decimal *prev = leading.value;
            leading = numkit_decimal_add(prev, tail, NUMKIT_MAX_PRECISION, mode(r));
            numkit_decimal_free(block.value);
            numkit_decimal_free(tail);
            numkit_decimal_free(prev);
            break;
        }
    }
    free(sorted);
    if (leading.value) return finish_scaled(x, leading, r, low);
    mpfr_set_zero(x, r == MPFR_RNDD ? -1 : 1);
    return 0;
}

int mpfr_set_flt(mpfr_ptr x, float v, mpfr_rnd_t r) { return mpfr_set_d(x, v, r); }
float mpfr_get_flt(mpfr_srcptr x, mpfr_rnd_t r) {
    int s = x->_mpfr_sign;
    if (mpfr_nan_p(x)) return NAN;
    if (mpfr_inf_p(x)) return s * INFINITY;
    if (mpfr_zero_p(x)) return s * 0.0f;
    long e = x->_mpfr_exp;
    if (e > FLT_MAX_EXP) return s * (r == MPFR_RNDN || away(s, r) ? INFINITY : FLT_MAX);
    long min_step = FLT_MIN_EXP - FLT_MANT_DIG;
    if (e < min_step) return s * (away(s, r) ? FLT_TRUE_MIN : 0.0f);
    mpz_t m, d;
    mpz_inits(m, d, NULL);
    long step = (e < FLT_MIN_EXP ? FLT_MIN_EXP : e) - FLT_MANT_DIG;
    long k = unpack(m, x) - step;
    if (k < 0) {
        mpz_setbit(d, -k);
        quotient(m, d, s < 0, r, 0);
    } else mpz_mul_2exp(m, m, k);
    unsigned long u = mpz_get_ui(m);
    mpz_clears(m, d, NULL);
    float y = e == FLT_MAX_EXP && u == (1UL << FLT_MANT_DIG) ? INFINITY : ldexpf((float)u, (int)step);
    return s * y;
}

/* Keep mixed rational operands exact through the numerator calculation,
 * only dividing by the denominator at the end. */
static int mixed_q(mpfr_ptr x, mpfr_srcptr y, mpq_srcptr q, mpfr_rnd_t r, char op) {
    int addsub = op == '+' || op == '-';
    int sign = mpq_sgn(q);
    /* MPFR preserves the input zero's sign when adding or subtracting
     * a rational with zero numerator, even for the extension 0/0. */
    if (addsub && !sign && mpfr_zero_p(y)) {
        mpfr_set_zero(x, y->_mpfr_sign);
        return 0;
    }
    /* MPFR accepts signed infinities n/0. Cross multiplication would
     * instead evaluate infinity times zero and lose the operand sign. */
    if (!mpz_sgn(mpq_denref(q))) {
        if (!sign) {
            /* MPFR 4.2.1 propagates 0/0 without raising the NaN flag
             * except for addition/subtraction with a nonfinite input. */
            if (addsub && !mpfr_number_p(y)) flags |= MPFR_FLAGS_NAN;
            x->_mpfr_exp = __MPFR_EXP_NAN;
        } else if (mpfr_nan_p(y)) {
            mpfr_set_nan(x);
        } else if (addsub) {
            if (op == '-') sign = -sign;
            if (mpfr_inf_p(y) && y->_mpfr_sign != sign) mpfr_set_nan(x);
            else mpfr_set_inf(x, sign);
        } else if (op == '*') {
            /* MPFR implements multiplication by n/0 as division by
             * signed zero, including the divide-by-zero flag. */
            if (mpfr_regular_p(y)) flags |= MPFR_FLAGS_DIVBY0;
            if (mpfr_zero_p(y)) mpfr_set_nan(x);
            else mpfr_set_inf(x, y->_mpfr_sign * sign);
        } else {
            if (mpfr_inf_p(y)) mpfr_set_nan(x);
            else mpfr_set_zero(x, y->_mpfr_sign * sign);
        }
        return 0;
    }
    /* A dyadic rational is exact at the numerator's bit length. Avoid
     * an intermediate decimal division that can hide the inexact flag. */
    if (mpz_popcount(mpq_denref(q)) == 1) {
        mpfr_t tmp;
        mpfr_init2(tmp, (long)mpz_sizeinbase(mpq_numref(q), 2));
        EXACT_OPERAND(mpfr_set_q(tmp, q, MPFR_RNDN));
        int t = arithmetic(x, y, tmp, r, op);
        mpfr_clear(tmp);
        return t;
    }
    __mpfr_struct v = *y;
    long shift = op == '*' || op == '/' ? normalized(&v) : 0;
    numkit_decimal *a = decimal(&v), *n = integer(mpq_numref(q)), *d = integer(mpq_denref(q));
    int m = mode(r);
    numkit_decimal_result top = numkit_decimal_mul(a, op == '*' ? n : d, NUMKIT_MAX_PRECISION, m);
    if (op == '+' || op == '-') {
        numkit_decimal *prev = top.value;
        top = (op == '+' ? numkit_decimal_add : numkit_decimal_sub)(prev, n, NUMKIT_MAX_PRECISION, m);
        numkit_decimal_free(prev);
    }
    numkit_decimal_result z = numkit_decimal_div(top.value, op == '/' ? n : d,
                                                  2 * x->_mpfr_prec + 32, m);
    numkit_decimal_free(a);
    numkit_decimal_free(n);
    numkit_decimal_free(d);
    numkit_decimal_free(top.value);
    return finish_scaled(x, z, r, shift);
}
#define MIX_Q(name, op) \
    int mpfr_##name##_q(mpfr_ptr x, mpfr_srcptr y, mpq_srcptr q, mpfr_rnd_t r) { \
        return mixed_q(x, y, q, r, op); \
    }
MIX_Q(add, '+')
MIX_Q(sub, '-')
MIX_Q(mul, '*')
MIX_Q(div, '/')

static int log_base(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, const char *base) {
    if (mpfr_zero_p(y)) return log_pole(x);
    numkit_decimal *b = parse(base);
    uint32_t p = unary_work(x, y);
    numkit_decimal_result top = natural_log(y, p, r);
    numkit_decimal_result bot = numkit_decimal_log(b, p, mode(r));
    numkit_decimal_result z = numkit_decimal_div(top.value, bot.value, p, mode(r));
    numkit_decimal_free(b);
    numkit_decimal_free(top.value);
    numkit_decimal_free(bot.value);
    return finish(x, z, r);
}
int mpfr_log2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && !mpfr_signbit(y) && mpfr_min_prec(y) == 1)
        return mpfr_set_si(x, y->_mpfr_exp - 1, r);
    return log_base(x, y, r, "2");
}
int mpfr_log10(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    /* A dyadic power of ten has odd part 5^n and binary scale n.
     * Bound n by the stored precision before constructing that power. */
    if (mpfr_regular_p(y) && !mpfr_signbit(y) && y->_mpfr_exp > 0) {
        long n = y->_mpfr_exp - mpfr_min_prec(y);
        if (n >= 0 && n <= y->_mpfr_prec / 2) {
            mpz_t m, five;
            mpz_inits(m, five, NULL);
            unpack(m, y);
            mpz_tdiv_q_2exp(m, m, mpz_scan1(m, 0));
            mpz_ui_pow_ui(five, 5, n);
            int exact = mpz_cmp(m, five) == 0;
            mpz_clears(m, five, NULL);
            if (exact) return mpfr_set_si(x, n, r);
        }
    }
    return log_base(x, y, r, "10");
}

int mpfr_exp2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_one(x, y->_mpfr_sign, r);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 63) {
        int overflow = !mpfr_signbit(y);
        return extreme(x, 1, overflow, (overflow && r == MPFR_RNDN) || away(1, r));
    }
    if (mpfr_integer_p(y) && fits(y, r, 0))
        return mpfr_set_ui_2exp(x, 1, mpfr_get_si(y, r), r);
    long k = 0;
    mpfr_t fraction;
    mpfr_init2(fraction, y->_mpfr_prec);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10) {
        struct environment saved = widen();
        k = mpfr_get_si(y, MPFR_RNDZ);
        mpfr_sub_si(fraction, y, k, MPFR_RNDN);
        restore(saved);
        y = fraction;
    }
    numkit_decimal *a = decimal(y), *two = parse("2");
    numkit_decimal_result z = numkit_decimal_pow(two, a, unary_work(x, y), mode(r));
    mpfr_clear(fraction);
    numkit_decimal_free(two);
    numkit_decimal_free(a);
    return finish_scaled(x, z, r, k);
}

/* Preserve binary range and directed rounding at the limiting values. */
static int hyperbolic(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, char op) {
    if (mpfr_nan_p(y)) { mpfr_set_nan(x); return 0; }
    if (mpfr_zero_p(y))
        return op == 'c' ? mpfr_set_ui(x, 1, r) : mpfr_set(x, y, r);
    if (mpfr_inf_p(y)) {
        if (op == 't') return mpfr_set_si(x, y->_mpfr_sign, r);
        if (op == 'e' && mpfr_signbit(y)) return mpfr_set_si(x, -1, r);
        mpfr_set_inf(x, op == 'c' ? 1 : y->_mpfr_sign);
        return 0;
    }
    /* The first corrections for sinh and tanh are cubic. For cosh the
     * quadratic correction to 1 is below half an ulp at this scale. */
    if (op == 'e' ? tiny(x, y) : tiny_cubic(x, y)) {
        if (op == 'c') return near_one(x, 1, r);
        int sign = y->_mpfr_sign;
        return near_value(x, y, op == 'e' ? 1 : op == 's' ? sign : -sign, r);
    }
    /* Preserve the side of the limit before the small exponential gets
     * lost in 1 - exp(y) or 1 - 2/(exp(2|y|) + 1). Beyond the cutoff
     * the correction is less than 2^(-p-3), well below half an ulp. */
    int saturates = op == 't' || (op == 'e' && mpfr_signbit(y));
    if (saturates && (y->_mpfr_exp > 31 ||
        fabs(mpfr_get_d(y, MPFR_RNDN)) * (op == 't' ? 2 : 1) > (x->_mpfr_prec + 4) * log(2.0))) {
        mpfr_t limit;
        mpfr_init2(limit, 2);
        EXACT_OPERAND(mpfr_set_si(limit, y->_mpfr_sign, MPFR_RNDN));
        int t = near_value(x, limit, -y->_mpfr_sign, r);
        mpfr_clear(limit);
        return t;
    }
    if (y->_mpfr_exp > 10 &&
        (y->_mpfr_exp > 31 || fabs(mpfr_get_d(y, MPFR_RNDN)) > x->_mpfr_prec + 64)) {
        __mpfr_struct a = *y;
        a._mpfr_sign = 1;
        return exp_scaled(x, &a, r, op == 'e' ? 0 : -1, op == 's' ? y->_mpfr_sign : 1);
    }
    uint32_t p = unary_work(x, y);
    if (y->_mpfr_exp < 0) {
        if (y->_mpfr_exp < -10000) unsupported("hyperbolic cancellation");
        /* Allow for cancellation of the common leading one, then for
         * two additional powers of y between successive odd terms.
         * The cubic term can cancel a low part of the input exactly. */
        p += (uint32_t)(-y->_mpfr_exp * 3 * 30103 / 100000) + 1;
    }
    decimal_unary fn = op == 'e' ? numkit_decimal_expm1 : op == 't' ? numkit_decimal_tanh :
                       op == 's' ? numkit_decimal_sinh : numkit_decimal_cosh;
    return unary(x, y, r, p, fn);
}
int mpfr_expm1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return hyperbolic(x, y, r, 'e'); }
int mpfr_sinh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return hyperbolic(x, y, r, 's'); }
int mpfr_cosh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return hyperbolic(x, y, r, 'c'); }
int mpfr_tanh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return hyperbolic(x, y, r, 't'); }
int mpfr_sinh_cosh(mpfr_ptr s, mpfr_ptr c, mpfr_srcptr y, mpfr_rnd_t r) {
    mpfr_t tmp;
    mpfr_init2(tmp, s->_mpfr_prec);
    int a = mpfr_sinh(tmp, y, r);
    int b = mpfr_cosh(c, y, r);
    mpfr_set(s, tmp, MPFR_RNDN);
    mpfr_clear(tmp);
    return (a < 0 ? 2 : a) + 4 * (b < 0 ? 2 : b);
}

int mpfr_max(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    if (mpfr_nan_p(a)) return mpfr_set(x, b, r);
    if (mpfr_nan_p(b)) return mpfr_set(x, a, r);
    int cmp = mpfr_cmp(a, b);
    return mpfr_set(x, cmp > 0 || (!cmp && mpfr_signbit(b)) ? a : b, r);
}
int mpfr_min(mpfr_ptr x, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    if (mpfr_nan_p(a)) return mpfr_set(x, b, r);
    if (mpfr_nan_p(b)) return mpfr_set(x, a, r);
    int cmp = mpfr_cmp(a, b);
    return mpfr_set(x, cmp < 0 || (!cmp && mpfr_signbit(a)) ? a : b, r);
}

/* Move an exact multiple of the degree out of the binary exponent.
 * This keeps the radicand compact for both roots and reciprocal roots. */
static int root_magnitude(mpfr_ptr x, mpfr_srcptr y, unsigned long n, int reciprocal,
                          mpfr_rnd_t r) {
    long shift = n <= LONG_MAX ? y->_mpfr_exp / (long)n : 0;
    __mpfr_struct magnitude = *y;
    magnitude._mpfr_exp -= shift * (long)n;
    uint32_t p = unary_work(x, y);
#ifdef NUMKIT_MPFR_STANDALONE
    if (n <= 1024) {
        /* Retain terminating dyadic results through decimal conversion. */
        uint32_t digits = p;
        if (digits < x->_mpfr_prec + 4) digits = x->_mpfr_prec + 4;
        /* Exact reciprocal roots are dyadic only for powers of two,
         * already reduced to a one-bit significand. At high precision
         * stay within the Rust root workspace if the requested binary
         * precision still fits with guard digits. */
        if (reciprocal && digits > 100000 && p <= 100000) digits = 100000;
        numkit_decimal *a = decimal(&magnitude);
        numkit_decimal_result z = reciprocal
            ? numkit_decimal_recip_nth_root(a, n, digits, mode(r))
            : numkit_decimal_nth_root(a, n, digits, mode(r));
        numkit_decimal_free(a);
        if (!(z.flags & NUMKIT_STATUS_INSUFFICIENT_STORAGE))
            return finish_scaled(x, z, r, reciprocal ? -shift : shift);
        numkit_decimal_free(z.value);
    }
    /* Outside the Rust integer-root workspace, the logarithmic path
     * below cannot certify an exact dyadic result. Binary powers of two
     * need only an exponent shift. Every other perfect nth power has
     * an odd part of at least 3^n and thus more than n bits. */
    long bits = mpfr_min_prec(y);
    long e = y->_mpfr_exp - bits;
    if (!e || (n <= LONG_MAX && e % (long)n == 0)) {
        if (bits == 1) {
            long scale = e ? e / (long)n : 0;
            return mpfr_set_si_2exp(x, y->_mpfr_sign, reciprocal ? -scale : scale, r);
        }
        if (!reciprocal && (unsigned long)bits > n)
            unsupported("exact root outside Decimal workspace");
    }
#else
    /* An exact dyadic root needs special care because 1/n might be
     * a repeating decimal. Strip powers of two before testing it. */
    mpz_t m, root;
    mpz_inits(m, root, NULL);
    long e = unpack(m, y);
    unsigned long zeros = mpz_scan1(m, 0);
    mpz_tdiv_q_2exp(m, m, zeros);
    e += (long)zeros;
    if (n <= LONG_MAX && e % (long)n == 0 && mpz_root(root, m, n)) {
        int t = store_integer(x, root, e / (long)n, y->_mpfr_sign, r);
        mpz_clears(m, root, NULL);
        return t;
    }
    mpz_clears(m, root, NULL);
#endif
    char degree[24];
    snprintf(degree, sizeof degree, "%s%lu", reciprocal ? "-" : "", n);
    numkit_decimal *den = parse(degree);
    magnitude._mpfr_sign = 1;
    /* The residual exponent can approach n. Reduce it inside ln
     * before dividing by n, so exp receives a bounded argument. */
    numkit_decimal_result logarithm = natural_log(&magnitude, p, r);
    numkit_decimal_result fraction = numkit_decimal_div(logarithm.value, den, p, mode(r));
    numkit_decimal_result z = numkit_decimal_exp(fraction.value, p, mode(r));
    numkit_decimal_free(logarithm.value);
    numkit_decimal_free(fraction.value);
    if (mpfr_signbit(y)) {
        numkit_decimal *prev = z.value, *minus = parse("-1");
        z = numkit_decimal_mul(prev, minus, p, mode(r));
        numkit_decimal_free(prev);
        numkit_decimal_free(minus);
    }
    numkit_decimal_free(den);
    return finish_scaled(x, z, r, reciprocal ? -shift : shift);
}

int mpfr_rootn_ui(mpfr_ptr x, mpfr_srcptr y, unsigned long n, mpfr_rnd_t r) {
    if (!n || (mpfr_signbit(y) && !(n & 1) && !mpfr_zero_p(y))) {
        mpfr_set_nan(x);
        return 0;
    }
    if (n == 1 || mpfr_inf_p(y)) return mpfr_set(x, y, r);
    if (mpfr_zero_p(y)) {
        mpfr_set_zero(x, n & 1 ? y->_mpfr_sign : 1);
        return 0;
    }
    if (n == 2) return mpfr_sqrt(x, y, r);
    if (mpfr_nan_p(y)) { mpfr_set_nan(x); return 0; }
    return root_magnitude(x, y, n, 0, r);
}

int mpfr_cbrt(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_rootn_ui(x, y, 3, r); }

static int inverse(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int cosine) {
    if (mpfr_zero_p(y) && !cosine) return mpfr_set(x, y, r);
    if (!cosine && tiny_cubic(x, y)) return near_value(x, y, y->_mpfr_sign, r);
    if (cosine && tiny(x, y)) {
        mpfr_t zero;
        mpfr_init2(zero, 2);
        mpfr_set_zero(zero, 1);
        int t = inverse(x, zero, r, 1);
        mpfr_clear(zero);
        return t;
    }
    if (mpfr_inf_p(y) || mpfr_nan_p(y) || mpfr_cmp_si(y, -1) < 0 || mpfr_cmp_ui(y, 1) > 0) {
        mpfr_set_nan(x);
        return 0;
    }
    int m = mode(r);
    uint32_t p = unary_work(x, y);
    numkit_decimal *a = decimal(y), *one = parse("1");
    numkit_decimal *sq = numkit_decimal_mul(a, a, NUMKIT_MAX_PRECISION, m).value;
    numkit_decimal *diff = numkit_decimal_sub(one, sq, NUMKIT_MAX_PRECISION, NUMKIT_ROUNDING_HALF_EVEN).value;
    numkit_decimal *b = numkit_decimal_sqrt(diff, p, m).value;
    numkit_decimal_result z = numkit_decimal_atan2(cosine ? b : a, cosine ? a : b, p, m);
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    numkit_decimal_free(one);
    numkit_decimal_free(sq);
    numkit_decimal_free(diff);
    return finish(x, z, r);
}
int mpfr_asin(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse(x, y, r, 0); }
int mpfr_acos(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse(x, y, r, 1); }

static int reciprocal(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r,
                      int (*fn)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t), int even, int direction) {
    /* The leading term is 1 for even functions and 1/y for odd ones.
     * For tiny powers of two, preserve the side of the exact boundary
     * even if the denominator would round to 1 or y. */
    if (mpfr_regular_p(y) && y->_mpfr_exp < -(x->_mpfr_prec + 4) / 2) {
        if (even) return near_one(x, direction, r);
        if (mpfr_min_prec(y) == 1) {
            __mpfr_struct inverse = *y;
            inverse._mpfr_exp = 2 - y->_mpfr_exp;
            return near_value(x, &inverse, direction * y->_mpfr_sign, r);
        }
        /* Otherwise 1/y is non-dyadic. Below both precision scales
         * the correction cannot cross a rounding boundary. */
        if (tiny(x, y)) return mpfr_ui_div(x, 1, y, r);
    }
    struct environment saved = widen();
    mpfr_t v;
    mpfr_init2(v, (x->_mpfr_prec > y->_mpfr_prec ? x->_mpfr_prec : y->_mpfr_prec) + 96);
    fn(v, y, MPFR_RNDN);
    restore(saved);
    int t = mpfr_ui_div(x, 1, v, r);
    mpfr_clear(v);
    return t;
}

#define RECIPROCAL(name, fn, even, direction) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        return reciprocal(x, y, r, mpfr_##fn, even, direction); \
    }
RECIPROCAL(cot, tan, 0, -1)
RECIPROCAL(sec, cos, 1, 1)
RECIPROCAL(csc, sin, 0, 1)
RECIPROCAL(coth, tanh, 0, 1)
RECIPROCAL(sech, cosh, 1, -1)
RECIPROCAL(csch, sinh, 0, -1)

static int inverse_hyperbolic(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, char op) {
    if (mpfr_nan_p(y) || (op == 'c' && mpfr_cmp_ui(y, 1) < 0)) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_zero_p(y)) return mpfr_set(x, y, r);
    __mpfr_struct mag = *y;
    mag._mpfr_sign = 1;
    if (op == 't' && mpfr_cmp_ui(&mag, 1) >= 0) {
        if (mpfr_cmp_ui(&mag, 1) == 0) {
            mpfr_set_inf(x, y->_mpfr_sign);
            flags |= MPFR_FLAGS_DIVBY0;
        } else mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_inf_p(y)) return mpfr_set(x, y, r);
    if (tiny_cubic(x, y)) return near_value(x, y, op == 't' ? y->_mpfr_sign : -y->_mpfr_sign, r);
    if (y->_mpfr_exp < -10000) unsupported("inverse hyperbolic cancellation");
    /* For extreme magnitudes use log(2|y|) without expanding y. The
     * correction is O(1/y²), below the working precision here. */
    mpfr_prec_t bits = x->_mpfr_prec + y->_mpfr_prec + 96;
    if (y->_mpfr_exp > bits) {
        struct environment saved = widen();
        mpfr_t a, b;
        mpfr_inits2(bits, a, b, (mpfr_ptr)0);
        mpfr_log(a, &mag, MPFR_RNDN);
        mpfr_const_log2(b, MPFR_RNDN);
        mpfr_add(a, a, b, MPFR_RNDN);
        restore(saved);
        int t = mpfr_setsign(x, a, mpfr_signbit(y), r);
        mpfr_clears(a, b, (mpfr_ptr)0);
        return t;
    }
    decimal_unary fn = op == 't' ? numkit_decimal_atanh :
                       op == 's' ? numkit_decimal_asinh : numkit_decimal_acosh;
    return unary(x, y, r, unary_work(x, y), fn);
}
int mpfr_asinh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 's'); }
int mpfr_acosh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 'c'); }
int mpfr_atanh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 't'); }

int mpfr_agm(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr z, mpfr_rnd_t r) {
    if ((mpfr_zero_p(y) && mpfr_number_p(z)) || (mpfr_zero_p(z) && mpfr_number_p(y))) {
        mpfr_set_zero(x, 1);
        return 0;
    }
    if (mpfr_unordered_p(y, z) || mpfr_sgn(y) < 0 || mpfr_sgn(z) < 0 ||
        (mpfr_inf_p(y) && mpfr_zero_p(z)) || (mpfr_inf_p(z) && mpfr_zero_p(y))) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_inf_p(y) || mpfr_inf_p(z)) { mpfr_set_inf(x, 1); return 0; }
    if (mpfr_equal_p(y, z)) return mpfr_set(x, y, r);
    struct environment saved = widen();
    mpfr_t a, b, next;
    mpfr_inits2(x->_mpfr_prec + 96, a, b, next, (mpfr_ptr)0);
    /* Factor out the larger exponent by homogeneity. The smaller
     * operand is b * 2^-gap. Halve the gap on each geometric step,
     * keeping even opposite extreme exponents out of the product. */
    __mpfr_struct big = *y, small = *z;
    if (big._mpfr_exp < small._mpfr_exp) { big = *z; small = *y; }
    long scale = normalized(&big);
    long gap = scale - normalized(&small);
    mpfr_set(a, &big, MPFR_RNDN);
    mpfr_set(b, &small, MPFR_RNDN);
    for (int i = 0; ; ++i) {
        if (i == 100) unsupported("AGM convergence");
        __mpfr_struct addend = *b;
        long limit = a->_mpfr_prec + 8;
        addend._mpfr_exp -= gap > limit ? limit : gap;
        mpfr_add(next, a, &addend, MPFR_RNDN);
        mpfr_div_2ui(next, next, 1, MPFR_RNDN);
        b->_mpfr_exp -= gap % 2;
        gap /= 2;
        mpfr_mul(b, a, b, MPFR_RNDN);
        mpfr_sqrt(b, b, MPFR_RNDN);
        if (!gap && (mpfr_equal_p(next, a) || mpfr_equal_p(next, b))) break;
        mpfr_swap(a, next);
    }
    restore(saved);
    int t = copy_shift(x, next, scale, 1, r);
    mpfr_clears(a, b, next, (mpfr_ptr)0);
    return t;
}

/* Guarded series for constants absent from the decimal C API. These are
 * finite approximations, without MPFR's correct-rounding guarantee. */
int mpfr_const_euler(mpfr_ptr x, mpfr_rnd_t r) {
    if (x->_mpfr_prec > 4096) unsupported("Euler constant precision");
    struct environment saved = widen();
    const mpfr_rnd_t m = MPFR_RNDN;
    long p = x->_mpfr_prec + 96;
    unsigned long n = (p + 4) / 5;
    /* Brent and McMillan's B1 formula: weight the harmonic numbers by
     * (n^k/k!)^2 and subtract log(n). The residual is O(exp(-4n)). */
    mpfr_t term, h, num, den, v;
    mpfr_inits2(p, term, h, num, den, v, (mpfr_ptr)0);
    mpfr_set_ui(term, 1, m);
    mpfr_set_ui(den, 1, m);
    mpfr_set_zero(num, 1);
    mpfr_set_zero(h, 1);
    for (unsigned long k = 1; k <= 5 * n; ++k) {
        mpfr_mul_ui(term, term, n * n, m);
        mpfr_div_ui(term, term, k * k, m);
        mpfr_add(den, den, term, m);
        mpfr_set_ui(v, 1, m);
        mpfr_div_ui(v, v, k, m);
        mpfr_add(h, h, v, m);
        mpfr_fma(num, h, term, num, m);
    }
    mpfr_div(num, num, den, m);
    mpfr_set_ui(v, n, m);
    mpfr_log(v, v, m);
    mpfr_sub(num, num, v, m);
    restore(saved);
    int t = mpfr_set(x, num, r);
    mpfr_clears(term, h, num, den, v, (mpfr_ptr)0);
    return t;
}

int mpfr_const_catalan(mpfr_ptr x, mpfr_rnd_t r) {
    if (x->_mpfr_prec > 4096) unsupported("Catalan constant precision");
    struct environment saved = widen();
    const mpfr_rnd_t m = MPFR_RNDN;
    long p = x->_mpfr_prec + 96;
    /* Ramanujan: 8G = pi log(2+sqrt(3)) +
     * 3 sum_{k>=0} 1 / (binom(2k,k) (2k+1)^2). */
    mpfr_t term, sum, a, b;
    mpfr_inits2(p, term, sum, a, b, (mpfr_ptr)0);
    mpfr_set_ui(term, 1, m);
    mpfr_set_ui(sum, 1, m);
    for (long k = 1; k <= p / 2; ++k) {
        long j = 2 * k + 1;
        mpfr_mul_ui(term, term, k, m);
        mpfr_div_ui(term, term, 2 * (2 * k - 1), m);
        mpfr_div_ui(a, term, j * j, m);
        mpfr_add(sum, sum, a, m);
    }
    mpfr_mul_ui(sum, sum, 3, m);
    mpfr_sqrt_ui(a, 3, m);
    mpfr_add_ui(a, a, 2, m);
    mpfr_log(a, a, m);
    mpfr_const_pi(b, m);
    mpfr_fma(sum, a, b, sum, m);
    mpfr_div_2ui(sum, sum, 3, m);
    restore(saved);
    int t = mpfr_set(x, sum, r);
    mpfr_clears(term, sum, a, b, (mpfr_ptr)0);
    return t;
}

#ifdef NUMKIT_MPFR_STANDALONE
/* Subnormals are multiples of 2^(emin - 1). The previous ternary
 * result tells quotient which way to break a rounded midpoint. */
int mpfr_subnormalize(mpfr_ptr x, int t, mpfr_rnd_t r) {
    if (mpfr_regular_p(x) && x->_mpfr_exp < emin + x->_mpfr_prec - 1) {
        mpz_t n, d;
        mpz_inits(n, d, NULL);
        long step = emin - 1;
        unsigned long bits = step - unpack(n, x);
        mpz_setbit(d, bits);
        if (r == MPFR_RNDNA)
            r = !t && mpz_scan1(n, 0) == bits - 1 ? MPFR_RNDA : MPFR_RNDN;
        t = quotient(n, d, x->_mpfr_sign < 0, r, (t > 0) - (t < 0));
        store_integer(x, n, step, x->_mpfr_sign, r);
        mpz_clears(n, d, NULL);
        flags |= MPFR_FLAGS_UNDERFLOW;
    }
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return t;
}

static int log_gamma(mpfr_ptr x, int *signp, mpfr_srcptr y, mpfr_rnd_t r) {
    if (signp) *signp = 1;
    if (mpfr_nan_p(y)) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_inf_p(y)) {
        mpfr_set_inf(x, 1);
        return 0;
    }
    if (mpfr_zero_p(y) || (y->_mpfr_sign < 0 && mpfr_integer_p(y))) {
        if (signp && mpfr_zero_p(y)) *signp = y->_mpfr_sign;
        mpfr_set_inf(x, 1);
        flags |= MPFR_FLAGS_DIVBY0;
        return 0;
    }
    if (tiny(x, y) && y->_mpfr_exp - mpfr_min_prec(y) < MIN_DYADIC_SHIFT) {
        /* ln|Γ(y)| = -ln|y| + O(y). Keep the binary scale separate. */
        if (signp) *signp = y->_mpfr_sign;
        else if (y->_mpfr_sign < 0) {
            mpfr_set_nan(x);
            return 0;
        }
        __mpfr_struct magnitude = *y;
        magnitude._mpfr_sign = 1;
        uint32_t p = unary_work(x, y);
        numkit_decimal_result log = natural_log(&magnitude, p, r);
        numkit_decimal *minus = parse("-1");
        numkit_decimal_result z = numkit_decimal_mul(minus, log.value, p, mode(r));
        numkit_decimal_free(log.value);
        numkit_decimal_free(minus);
        return finish(x, z, r);
    }
    if (y->_mpfr_exp - y->_mpfr_prec > MAX_DYADIC_SHIFT &&
        y->_mpfr_exp > x->_mpfr_prec + 128) {
        /* The leading Stirling term y (ln(y) - 1) suffices when the
         * O(ln(y)) correction is below the working precision. */
        __mpfr_struct m = *y;
        long e = normalized(&m);
        uint32_t p = unary_work(x, y);
        numkit_decimal_result log = natural_log(y, p, r);
        numkit_decimal *a = decimal(&m), *one = parse("1");
        numkit_decimal *factor = numkit_decimal_sub(log.value, one, p, mode(r)).value;
        numkit_decimal_result z = numkit_decimal_mul(a, factor, p, mode(r));
        numkit_decimal_free(log.value);
        numkit_decimal_free(one);
        numkit_decimal_free(factor);
        numkit_decimal_free(a);
        return finish_scaled(x, z, r, e);
    }
    numkit_decimal *a = decimal(y);
    numkit_decimal_log_gamma_result z = numkit_decimal_log_gamma(a, unary_work(x, y), mode(r));
    numkit_decimal_free(a);
    if (signp) *signp = z.sign;
    else if (z.sign < 0) {
        numkit_decimal_free(z.value);
        mpfr_set_nan(x);
        return 0;
    }
    return finish(x, (numkit_decimal_result){z.value, z.flags}, r);
}

int mpfr_lgamma(mpfr_ptr x, int *sign, mpfr_srcptr y, mpfr_rnd_t r) {
    return log_gamma(x, sign, y, r);
}

int mpfr_lngamma(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    return log_gamma(x, NULL, y, r);
}
#endif

#ifdef NUMKIT_MPFR_STANDALONE
#ifdef MPFR_WANT_FLOAT128
#include "standalone-float128.inc"
#endif
#ifdef MPFR_WANT_DECIMAL_FLOATS
#include "standalone-decimal.inc"
#endif
#include "standalone-abi.inc"
#include "standalone-units.inc"
#include "standalone-erandom.inc"
#include "standalone-nrandom.inc"
#include "standalone-special.inc"
#include "standalone-beta.inc"
#include "standalone-powers.inc"
#include "standalone-gamma-inc.inc"
#include "standalone-fractions.inc"
#include "standalone-fpif.inc"
#include "standalone-printf.inc"
#endif
