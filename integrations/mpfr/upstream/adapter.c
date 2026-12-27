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
#include <strings.h>
#include <gmp.h>
#define MPFR_USE_NO_MACRO
#include <mpfr.h>
#include "../convert.h"

_Static_assert(GMP_NUMB_BITS == 64 && sizeof(long) == 8, "LP64 without nails");

_Noreturn void unsupported(const char *name) {
    fprintf(stderr, "NUMKIT_UNSUPPORTED %s\n", name);
    fflush(stderr);
    _Exit(86);
}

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
const char *mpfr_get_patches(void) { return ""; }
int mpfr_buildopt_tls_p(void) { return 1; }
void mpfr_free_cache(void) {}
void mpfr_free_cache2(mpfr_free_cache_t which) { (void)which; }
void mpfr_free_pool(void) {}

void mpfr_set_default_prec(mpfr_prec_t p) { precision = p; }
mpfr_prec_t mpfr_get_default_prec(void) { return precision; }
void mpfr_set_default_rounding_mode(mpfr_rnd_t r) { rounding = r; }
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

#define LIMIT(name) \
    mpfr_exp_t mpfr_get_##name(void) { return name; } \
    mpfr_exp_t mpfr_get_##name##_min(void) { return MPFR_EMIN_DEFAULT; } \
    mpfr_exp_t mpfr_get_##name##_max(void) { return MPFR_EMAX_DEFAULT; } \
    int mpfr_set_##name(mpfr_exp_t e) { \
        if (e < MPFR_EMIN_DEFAULT || e > MPFR_EMAX_DEFAULT) return 1; \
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

static size_t limbs(mpfr_prec_t p) {
    if (p < 1 || p > 1000000)
        unsupported("precision");
    return (size_t)(p + 63) / 64;
}

void mpfr_init2(mpfr_ptr x, mpfr_prec_t p) {
    x->_mpfr_d = calloc(limbs(p), sizeof(mp_limb_t));
    if (!x->_mpfr_d) abort();
    x->_mpfr_prec = p;
    x->_mpfr_sign = 1;
    x->_mpfr_exp = __MPFR_EXP_NAN;
}

void mpfr_init(mpfr_ptr x) { mpfr_init2(x, precision); }
void mpfr_clear(mpfr_ptr x) { free(x->_mpfr_d); }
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
        return extreme(x, sign, 1, r == MPFR_RNDN || away(sign, r));
    if (shift < emin - e) {
        int up = away(sign, r);
        if (shift == emin - e - 1 && r == MPFR_RNDN) {
            mpz_mul_2exp(n, n, 1);
            up = mpz_cmp(n, d) > 0;
        }
        return extreme(x, sign, 0, up);
    }
    e += shift;
    mpz_mul_2exp(n, n, x->_mpfr_prec);
    int t = quotient(n, d, sign < 0, r, 0);
    if (mpz_sizeinbase(n, 2) > (size_t)x->_mpfr_prec) {
        mpz_tdiv_q_2exp(n, n, 1);
        if (++e > emax) return extreme(x, sign, 1, 1);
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
        return mpfr_set(x, x, r);
    if (t && mpfr_inf_p(x)) flags |= MPFR_FLAGS_OVERFLOW;
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return t;
}

#define SHIFT(name, type, delta) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, type k, mpfr_rnd_t r) { \
        return copy_shift(x, y, delta, y->_mpfr_sign, r); \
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
    if (!mpfr_regular_p(x)) return;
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
        t = quotient(z, d, sign < 0, r, 0);
        mpz_clear(d);
    }
    if (sign < 0) mpz_neg(z, z);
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
    int t = mpfr_set_z_2exp(x, z, -x->_mpfr_prec, MPFR_RNDN);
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
        /* Beyond these shifts only the ordering matters. */ \
        if (e > 2 * MPFR_EMAX_DEFAULT) e = 2 * MPFR_EMAX_DEFAULT; \
        if (e < 2 * MPFR_EMIN_DEFAULT) e = 2 * MPFR_EMIN_DEFAULT; \
        EXACT_OPERAND(mpfr_set_##name##_2exp(tmp, y, e, MPFR_RNDN)); \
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
    if (!mpfr_number_p(x)) return mpfr_sgn(x);
    mpq_t q;
    mpq_init(q);
    mpfr_get_q(q, x);
    int cmp = mpq_cmp(q, y);
    mpq_clear(q);
    return cmp;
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

/* Parse the integer significand once, then round in the destination
 * radix. The tests use base 2, base 10, and hexadecimal data files. */
/* Bound base^scale by two integers times a common power of two. Round
 * both endpoints of the resulting interval. For huge decimal inputs
 * this uses space proportional to precision instead of the exponent. */
static int large_input(mpfr_ptr x, mpz_srcptr n, unsigned base, long scale,
                       int sign, mpfr_rnd_t r) {
    if (!mpz_sgn(n)) { mpfr_set_zero(x, sign); return 0; }
    if (scale < -4294967295L || scale > 4294967295L) unsupported("input exponent");
    unsigned long power = labs(scale);
    long shift = 0, p = x->_mpfr_prec + 128;
    mpz_t lo, hi, u, v;
    mpz_inits(lo, hi, u, v, NULL);
    mpz_set_ui(lo, 1);
    mpz_set_ui(hi, 1);
    for (unsigned long bit = 1UL << 31; bit; bit >>= 1) {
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
    mpfr_t check;
    mpfr_init2(check, x->_mpfr_prec);
    mpfr_flags_t saved = flags;
    int left = store(check, u, hi, shift, sign, r);
    mpfr_flags_t first = flags;
    flags = saved;
    int right = store(x, v, lo, shift, sign, r);
    if (left != right || flags != first || !mpfr_equal_p(check, x))
        unsupported("input rounding ambiguity");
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
    if ((!base || base == 16) && !strncasecmp(s, "0x", 2)) { base = 16; s += 2; }
    else if ((!base || base == 2) && !strncasecmp(s, "0b", 2)) { base = 2; s += 2; }
    if (!base) base = 10;
    if (base < 2 || base > 36) unsupported("input radix");
    int point = 0, any = 0;
    long scale = 0, binary = 0;
    mpz_t n, d;
    mpz_init(n);
    mpz_init_set_ui(d, 1);
    for (;; s++) {
        int c = tolower((unsigned char)*s);
        if (c == '.' && !point) { point = 1; continue; }
        int v = isdigit(c) ? c - '0' : c >= 'a' && c <= 'z' ? 10 + c - 'a' : base;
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
            if (tail != s + 1) {
                s = tail;
                if (c == 'p') binary = e;
                else if (__builtin_add_overflow(scale, e, &scale)) unsupported("input exponent");
            }
        }
        if (end) *end = (char *)s;
    }
    if (base == 2 || base == 16) {
        if (base == 16 && __builtin_mul_overflow(scale, 4L, &scale)) unsupported("input exponent");
        if (__builtin_add_overflow(binary, scale, &binary)) unsupported("binary exponent");
    } else {
        if (scale < -100000 || scale > 100000) {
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
    int length = 0;
    if (fscanf(file, "%ms%n", &token, &length) != 1) return 0;
    int err = mpfr_set_str(x, token, base, r);
    free(token);
    return err ? 0 : (size_t)length;
}

/* Transfer a finite dyadic exactly, then call the numkit Decimal kernels.
 * Bound decimal expansion independently of the binary exponent limits. */
static numkit_decimal *decimal(mpfr_srcptr x) {
    if (mpfr_nan_p(x)) return parse("NaN");
    if (mpfr_inf_p(x)) return parse(mpfr_signbit(x) ? "-Infinity" : "Infinity");
    if (mpfr_zero_p(x)) return parse(mpfr_signbit(x) ? "-0" : "0");
    mpz_t m;
    mpz_init(m);
    long shift = unpack(m, x);
    if (shift < -100000 || shift > 100000) unsupported("decimal expansion");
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
    switch (numkit_decimal_class(v)) {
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
        if (ratio(n, d, v)) unsupported("decimal exponent");
        t = store(x, n, d, shift, sign, r);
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

#define BINARY(name, op, digits) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) { \
        numkit_decimal *a = decimal(y), *b = decimal(w); \
        numkit_decimal_result z = numkit_decimal_##op(a, b, digits, mode(r)); \
        numkit_decimal_free(a); \
        numkit_decimal_free(b); \
        return finish(x, z, r); \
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

static int arithmetic(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r, char op) {
    __mpfr_struct left = *y, right = *w;
    long shift;
    if (op == '+' || op == '-') shift = align_pair(&left, &right, x->_mpfr_prec);
    else {
        shift = normalized(&left);
        long rhs = normalized(&right);
        shift += op == '*' ? rhs : -rhs;
    }
    numkit_decimal *a = decimal(&left), *b = decimal(&right);
    numkit_decimal_result z;
    uint32_t p = NUMKIT_MAX_PRECISION;
    switch (op) {
    case '+': z = numkit_decimal_add(a, b, p, mode(r)); break;
    case '-': z = numkit_decimal_sub(a, b, p, mode(r)); break;
    case '*': z = numkit_decimal_mul(a, b, p, mode(r)); break;
    default: z = numkit_decimal_div(a, b, 2 * x->_mpfr_prec + 32, mode(r)); break;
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
    numkit_decimal_result z = numkit_decimal_sqrt(a, 2 * x->_mpfr_prec + 32, mode(r));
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
static int near_value(mpfr_ptr x, mpfr_srcptr y, int direction, mpfr_rnd_t r) {
    int sign = y->_mpfr_sign;
    int t = mpfr_set(x, y, r);
    if (t && r == MPFR_RNDN && mpfr_min_prec(y) == x->_mpfr_prec + 1) {
        return mpfr_set(x, y, direction > 0 ? MPFR_RNDU : MPFR_RNDD);
    }
    if (t) return t;
    flags |= MPFR_FLAGS_INEXACT;
    if (r != MPFR_RNDN && r != MPFR_RNDF && (away(sign, r) ? sign : -sign) == direction) {
        adjacent(x, direction);
        return direction;
    }
    return -direction;
}
static int near_one(mpfr_ptr x, int direction, mpfr_rnd_t r) {
    mpfr_t one;
    mpfr_init2(one, 2);
    mpfr_set_ui(one, 1, MPFR_RNDN);
    int t = near_value(x, one, direction, r);
    mpfr_clear(one);
    return t;
}

int mpfr_log(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    __mpfr_struct m = *y;
    long e = 0;
    if (mpfr_regular_p(y) && labs(y->_mpfr_exp) > 1024) e = normalized(&m);
    numkit_decimal *a = decimal(&m);
    numkit_decimal_result z = numkit_decimal_log(a, work(x), mode(r));
    numkit_decimal_free(a);
    if (e) {
        numkit_decimal *two = parse("2");
        numkit_decimal *ln2 = numkit_decimal_log(two, work(x), mode(r)).value;
        char buf[40];
        snprintf(buf, sizeof buf, "%ld", e);
        numkit_decimal *k = parse(buf), *prev = z.value;
        z = numkit_decimal_fma(k, ln2, prev, work(x), mode(r));
        numkit_decimal_free(k);
        numkit_decimal_free(two);
        numkit_decimal_free(ln2);
        numkit_decimal_free(prev);
    }
    return finish(x, z, r);
}

/* Compute exp(a) as exp(a - k*ln(2)) * 2^k for large a. The final
 * binary exponent adjustment is exact and performed before range checks. */
static int exp_scaled(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, long adjust, int sign) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > 31) {
        int overflow = !mpfr_signbit(y);
        return extreme(x, sign, overflow, (overflow && r == MPFR_RNDN) || away(sign, r));
    }
    uint32_t p = work(x);
    numkit_decimal *a = decimal(y);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10) {
        long k = (long)(mpfr_get_d(y, MPFR_RNDN) / log(2.0));
        char buf[40];
        snprintf(buf, sizeof buf, "%ld", -k);
        numkit_decimal *minus = parse(buf), *two = parse("2");
        numkit_decimal *ln2 = numkit_decimal_log(two, p + 16, mode(r)).value;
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
    return finish_scaled(x, z, r, adjust);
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
        if (gap < -guard && !mpfr_signbit(w)) {
            /* atan(t) differs from t by -t^3/3 + O(t^5). Keep the
             * correction direction for exact dyadic ratios. */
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
    numkit_decimal_result z = numkit_decimal_atan2(left, right, work(x), mode(r));
    numkit_decimal_free(left);
    numkit_decimal_free(right);
    return finish(x, z, r);
}

int mpfr_sin(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_value(x, y, -y->_mpfr_sign, r);
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = numkit_decimal_sin(a, work(x), mode(r));
    numkit_decimal_free(a);
    return finish(x, z, r);
}
int mpfr_cos(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_one(x, -1, r);
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = numkit_decimal_cos(a, work(x), mode(r));
    numkit_decimal_free(a);
    return finish(x, z, r);
}
BINARY(fmod, rem, NUMKIT_MAX_PRECISION)
int mpfr_pow(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    if (mpfr_zero_p(w) || (!mpfr_nan_p(y) && mpfr_cmp_ui(y, 1) == 0))
        return mpfr_set_ui(x, 1, r);
    __mpfr_struct base = *y;
    long shift = 0;
    if (mpfr_regular_p(y) && mpfr_regular_p(w)) {
        if (mpfr_integer_p(w) && w->_mpfr_exp <= 16) {
            /* Raise a significand in [1,2) to an integer power. */
            long n = mpfr_get_si(w, MPFR_RNDN);
            shift = (base._mpfr_exp - 1) * n;
            base._mpfr_exp = 1;
        } else if (labs(y->_mpfr_exp) > 1024 || w->_mpfr_exp > 16 || tiny(x, w)) {
            if (mpfr_signbit(y) && !mpfr_integer_p(w)) {
                mpfr_set_nan(x);
                return 0;
            }
            int neg = mpfr_signbit(y) && w->_mpfr_exp == mpfr_min_prec(w);
            base._mpfr_sign = 1;
            if (mpfr_cmp_ui(&base, 1) == 0) return mpfr_set_si(x, neg ? -1 : 1, r);
            mpfr_t exponent;
            mpfr_flags_t saved = flags;
            mpfr_init2(exponent, x->_mpfr_prec + y->_mpfr_prec + 96);
            mpfr_log(exponent, &base, MPFR_RNDN);
            mpfr_mul(exponent, exponent, w, MPFR_RNDN);
            flags = saved;
            int t;
            if (tiny(x, exponent)) t = near_one(x, exponent->_mpfr_sign, r);
            else t = exp_scaled(x, exponent, r, 0, neg ? -1 : 1);
            mpfr_clear(exponent);
            return t;
        }
    }
    numkit_decimal *a = decimal(&base), *b = decimal(w);
    numkit_decimal_result z = numkit_decimal_pow(a, b, 2 * x->_mpfr_prec + 32, mode(r));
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
    mpfr_t tmp;
    mpfr_init2(tmp, s->_mpfr_prec);
    int a = mpfr_sin(tmp, y, r);
    int b = mpfr_cos(c, y, r);
    mpfr_set(s, tmp, MPFR_RNDN);
    mpfr_clear(tmp);
    return (a < 0 ? 2 : a) + 4 * (b < 0 ? 2 : b);
}

int mpfr_sqrt_ui(mpfr_ptr x, unsigned long y, mpfr_rnd_t r) {
    mpfr_t tmp;
    mpfr_init2(tmp, 64);
    EXACT_OPERAND(mpfr_set_ui(tmp, y, MPFR_RNDN));
    int t = mpfr_sqrt(x, tmp, r);
    mpfr_clear(tmp);
    return t;
}

#define MIX(op, name, type, digits) \
    int mpfr_##op##_##name(mpfr_ptr x, mpfr_srcptr y, type v, mpfr_rnd_t r) { \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        EXACT_OPERAND(mpfr_set_##name(tmp, v, MPFR_RNDN)); \
        int t = mpfr_##op(x, y, tmp, r); \
        mpfr_clear(tmp); \
        return t; \
    }
#define LEFT(op, name, type, digits) \
    int mpfr_##name##_##op(mpfr_ptr x, type v, mpfr_srcptr y, mpfr_rnd_t r) { \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        EXACT_OPERAND(mpfr_set_##name(tmp, v, MPFR_RNDN)); \
        int t = mpfr_##op(x, tmp, y, r); \
        mpfr_clear(tmp); \
        return t; \
    }
#define MIXED(name, type, digits) \
    MIX(add, name, type, digits) \
    MIX(sub, name, type, digits) \
    MIX(mul, name, type, digits) \
    MIX(div, name, type, digits) \
    LEFT(sub, name, type, digits)

MIXED(si, long, 64)
MIXED(ui, unsigned long, 64)
MIXED(d, double, 53)
MIXED(z, mpz_srcptr, (long)mpz_sizeinbase(v, 2))
LEFT(div, si, long, 64)
LEFT(div, ui, unsigned long, 64)
LEFT(div, d, double, 53)
MIX(pow, ui, unsigned long, 64)
MIX(pow, si, long, 64)
MIX(pow, z, mpz_srcptr, (long)mpz_sizeinbase(v, 2))

/* Generate random bits through the leading one, then a full significand
 * and a guard bit. The remaining uniform tail is nonzero almost surely. */
int mpfr_urandom(mpfr_ptr x, gmp_randstate_t state, mpfr_rnd_t r) {
    mpz_t m, tail;
    mpz_inits(m, tail, NULL);
    long p = x->_mpfr_prec + 1, shift = -p;
    do {
        mpz_urandomb(m, state, 64);
        shift -= 64;
    } while (!mpz_sgn(m));
    mpz_urandomb(tail, state, p);
    mpz_mul_2exp(m, m, p);
    mpz_add(m, m, tail);
    mpz_setbit(m, 0);
    int t = mpfr_set_z_2exp(x, m, shift, r);
    mpz_clears(m, tail, NULL);
    return t;
}

static int fits(mpfr_srcptr x, mpfr_rnd_t r, int uns) {
    if (!mpfr_number_p(x) || x->_mpfr_exp > 64) return 0;
    mpz_t z;
    mpz_init(z);
    mpfr_get_z(z, x, r);
    int ok = uns ? mpz_fits_ulong_p(z) : mpz_fits_slong_p(z);
    mpz_clear(z);
    return ok;
}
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
    mpq_t q;
    mpq_init(q);
    mpq_set_f(q, y);
    int t = mpfr_set_q(x, q, r);
    mpq_clear(q);
    return t;
}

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
    if (x->_mpfr_exp > LDBL_MAX_EXP || x->_mpfr_exp < LDBL_MIN_EXP)
        unsupported("long double exponent");
    mpfr_flags_t saved = flags;
    mpfr_t tmp;
    mpfr_init2(tmp, LDBL_MANT_DIG);
    mpfr_set(tmp, x, r);
    long double value = 0;
    size_t n = limbs(tmp->_mpfr_prec);
    for (size_t i = n; i; --i) value = ldexpl(value, 64) + tmp->_mpfr_d[i - 1];
    value = ldexpl(value, (int)tmp->_mpfr_exp - (int)(n * 64)) * tmp->_mpfr_sign;
    mpfr_clear(tmp);
    flags = saved;
    return value;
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
    if (range) return range;
    if (t) flags |= MPFR_FLAGS_INEXACT;
    return integral ? t : 2 * t;
}
int mpfr_round(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDNA); }
int mpfr_floor(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDD); }
int mpfr_ceil(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDU); }
int mpfr_trunc(mpfr_ptr x, mpfr_srcptr y) { return mpfr_rint(x, y, MPFR_RNDZ); }

/* Do the conversion for output in integer arithmetic. Binary output
 * also works for huge exponents without materializing a giant integer. */
size_t mpfr_get_str_ndigits(int base, mpfr_prec_t p) {
    if (base < 2 || base > 36) unsupported("output radix");
    int power = !(base & (base - 1));
    return 1 + (size_t)ceil((p - power) / log2((double)base));
}
void mpfr_free_str(char *s) { free(s); }

char *mpfr_get_str(char *buf, mpfr_exp_t *exp, int base, size_t digits,
                   mpfr_srcptr x, mpfr_rnd_t r) {
    if (base < 2 || base > 36) unsupported("output radix");
    if (!digits) digits = mpfr_get_str_ndigits(base, x->_mpfr_prec);
    if (digits > 1000000) unsupported("output length");
    if (!buf) buf = malloc(digits + 8);
    if (!buf) abort();
    char *out = buf;
    if (mpfr_signbit(x) && !mpfr_nan_p(x)) *out++ = '-';
    if (!mpfr_number_p(x)) {
        strcpy(out, mpfr_nan_p(x) ? "@NaN@" : "@Inf@");
        return buf;
    }
    if (mpfr_zero_p(x)) {
        *exp = 0;
        memset(out, '0', digits);
        out[digits] = 0;
        return buf;
    }
    mpz_t n, d, power;
    mpz_inits(n, d, power, NULL);
    long shift = unpack(n, x);
    long e = x->_mpfr_exp;
    mpz_set_ui(d, 1);
    if (base == 2) {
        shift -= e;
    } else {
        if (labs(shift) > 100000) unsupported("output exponent");
        e = (long)floor((e - 1) / log2((double)base)) + 1;
        if (shift < 0) mpz_mul_2exp(d, d, -shift);
        else mpz_mul_2exp(n, n, shift);
        mpz_ui_pow_ui(power, base, labs(e));
        if (e < 0) mpz_mul(n, n, power);
        else mpz_mul(d, d, power);
        while (mpz_cmp(n, d) >= 0) { ++e; mpz_mul_ui(d, d, base); }
        mpz_mul_ui(power, n, base);
        while (mpz_cmp(power, d) < 0) {
            --e;
            mpz_set(n, power);
            mpz_mul_ui(power, n, base);
        }
        shift = 0;
    }
    if (shift < 0) mpz_mul_2exp(d, d, -shift);
    mpz_ui_pow_ui(power, base, digits);
    mpz_mul(n, n, power);
    quotient(n, d, mpfr_signbit(x), r, 0);
    if (mpz_cmp(n, power) == 0) {
        ++e;
        mpz_divexact_ui(n, n, base);
    }
    mpz_get_str(out, base, n);
    *exp = e;
    mpz_clears(n, d, power, NULL);
    return buf;
}

size_t mpfr_out_str(FILE *file, int base, size_t digits, mpfr_srcptr x, mpfr_rnd_t r) {
    if (!file) file = stdout;
    mpfr_exp_t e = 0;
    char *s = mpfr_get_str(NULL, &e, base, digits, x, r);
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
    free(s);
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
    long e = mpfr_get_z_2exp(lo, x);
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
    e -= width - x->_mpfr_prec;
    mpfr_set_z_2exp(a, lo, e, to);
    mpfr_set_z_2exp(b, hi, e, to);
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
    if (tiny(x, y)) return near_value(x, y, -1, r);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10000) return mpfr_log(x, y, r);
    numkit_decimal *a = decimal(y), *one = parse("1");
    numkit_decimal_result b = numkit_decimal_add(a, one, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_result z = numkit_decimal_log(b.value, work(x), mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(one);
    numkit_decimal_free(b.value);
    return finish(x, z, r);
}

int mpfr_atan(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_value(x, y, -y->_mpfr_sign, r);
    mpfr_t one;
    mpfr_init2(one, 2);
    mpfr_set_ui(one, 1, MPFR_RNDN);
    int t = mpfr_atan2(x, y, one, r);
    mpfr_clear(one);
    return t;
}

int mpfr_tan(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_value(x, y, y->_mpfr_sign, r);
    numkit_decimal *a = decimal(y);
    numkit_decimal_result s = numkit_decimal_sin(a, work(x), mode(r));
    numkit_decimal_result c = numkit_decimal_cos(a, work(x), mode(r));
    numkit_decimal_result z = numkit_decimal_div(s.value, c.value, work(x), mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(s.value);
    numkit_decimal_free(c.value);
    return finish(x, z, r);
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
int mpfr_sum(mpfr_ptr x, const mpfr_ptr *a, unsigned long count, mpfr_rnd_t r) {
    if (!count) { mpfr_set_zero(x, 1); return 0; }
    if (count == 1) return mpfr_set(x, a[0], r);
    if (count == 2) return mpfr_add(x, a[0], a[1], r);
    numkit_decimal_result sum = {decimal(a[0]), 0};
    for (unsigned long i = 1; i < count; ++i) {
        numkit_decimal *v = decimal(a[i]), *prev = sum.value;
        sum = numkit_decimal_add(prev, v, NUMKIT_MAX_PRECISION, mode(r));
        numkit_decimal_free(v);
        numkit_decimal_free(prev);
    }
    return finish(x, sum, r);
}

int mpfr_set_flt(mpfr_ptr x, float v, mpfr_rnd_t r) { return mpfr_set_d(x, v, r); }
float mpfr_get_flt(mpfr_srcptr x, mpfr_rnd_t r) {
    double d = mpfr_get_d(x, r);
    float f = (float)d;
    if (!isfinite(d) || f == d || r == MPFR_RNDN) return f;
    int up = r == MPFR_RNDU || (r == MPFR_RNDZ && d < 0) || (r == MPFR_RNDA && d > 0);
    if (up && f < d) return nextafterf(f, INFINITY);
    if (!up && f > d) return nextafterf(f, -INFINITY);
    return f;
}

/* Keep mixed rational operands exact through the numerator calculation,
 * only dividing by the denominator at the end. */
static int mixed_q(mpfr_ptr x, mpfr_srcptr y, mpq_srcptr q, mpfr_rnd_t r, char op) {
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
    if (mpfr_regular_p(y) && labs(y->_mpfr_exp) > 1024) {
        mpfr_t v, log_b;
        mpfr_init2(v, x->_mpfr_prec + 64);
        mpfr_init2(log_b, x->_mpfr_prec + 64);
        mpfr_log(v, y, MPFR_RNDN);
        mpfr_set_ui(log_b, strtoul(base, NULL, 10), MPFR_RNDN);
        mpfr_log(log_b, log_b, MPFR_RNDN);
        int t = mpfr_div(x, v, log_b, r);
        mpfr_clear(log_b);
        mpfr_clear(v);
        return t;
    }
    numkit_decimal *a = decimal(y), *b = parse(base);
    uint32_t p = work(x);
    numkit_decimal_result top = numkit_decimal_log(a, p, mode(r));
    numkit_decimal_result bot = numkit_decimal_log(b, p, mode(r));
    numkit_decimal_result z = numkit_decimal_div(top.value, bot.value, p, mode(r));
    numkit_decimal_free(a);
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
int mpfr_log10(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return log_base(x, y, r, "10"); }

int mpfr_exp2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (tiny(x, y)) return near_one(x, y->_mpfr_sign, r);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 31) {
        int overflow = !mpfr_signbit(y);
        return extreme(x, 1, overflow, (overflow && r == MPFR_RNDN) || away(1, r));
    }
    if (mpfr_integer_p(y) && fits(y, r, 0))
        return mpfr_set_ui_2exp(x, 1, mpfr_get_si(y, r), r);
    long k = 0;
    mpfr_t fraction;
    mpfr_init2(fraction, y->_mpfr_prec);
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10) {
        k = mpfr_get_si(y, MPFR_RNDZ);
        mpfr_sub_si(fraction, y, k, MPFR_RNDN);
        y = fraction;
    }
    numkit_decimal *a = decimal(y), *two = parse("2");
    mpfr_clear(fraction);
    numkit_decimal_result z = numkit_decimal_pow(two, a, work(x), mode(r));
    numkit_decimal_free(two);
    numkit_decimal_free(a);
    return finish_scaled(x, z, r, k);
}

/* Guard the subtraction near zero. Use exp(-|x|) so tanh avoids inf/inf. */
static int hyperbolic(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, char op) {
    if (mpfr_zero_p(y))
        return op == 'c' ? mpfr_set_ui(x, 1, r) : mpfr_set(x, y, r);
    if (mpfr_inf_p(y)) {
        if (op == 't') return mpfr_set_si(x, y->_mpfr_sign, r);
        if (op == 'e' && mpfr_signbit(y)) return mpfr_set_si(x, -1, r);
        mpfr_set_inf(x, op == 'c' ? 1 : y->_mpfr_sign);
        return 0;
    }
    if (tiny(x, y)) {
        if (op == 'c') return near_one(x, 1, r);
        int sign = y->_mpfr_sign;
        return near_value(x, y, op == 'e' ? 1 : op == 's' ? sign : -sign, r);
    }
    if (mpfr_regular_p(y) && y->_mpfr_exp > 10 &&
        (y->_mpfr_exp > 31 || fabs(mpfr_get_d(y, MPFR_RNDN)) > x->_mpfr_prec + 64)) {
        if (op == 't' || (op == 'e' && mpfr_signbit(y))) {
            mpfr_t limit;
            mpfr_init2(limit, 2);
            mpfr_set_si(limit, y->_mpfr_sign, MPFR_RNDN);
            int t = near_value(x, limit, -y->_mpfr_sign, r);
            mpfr_clear(limit);
            return t;
        }
        __mpfr_struct a = *y;
        a._mpfr_sign = 1;
        return exp_scaled(x, &a, r, op == 'e' ? 0 : -1, op == 's' ? y->_mpfr_sign : 1);
    }
    uint32_t p = work(x);
    if (mpfr_regular_p(y) && y->_mpfr_exp < 0) {
        if (y->_mpfr_exp < -10000) unsupported("hyperbolic cancellation");
        p += (uint32_t)(-y->_mpfr_exp * 30103 / 100000) + 1;
    }
    int m = mode(r);
    numkit_decimal *a = decimal(y), *factor = parse(op == 't' ? (mpfr_signbit(y) ? "2" : "-2") : "1");
    numkit_decimal *arg = numkit_decimal_mul(a, factor, NUMKIT_MAX_PRECISION, m).value;
    numkit_decimal *v = numkit_decimal_exp(arg, p, m).value;
    numkit_decimal *one = parse("1"), *two = parse("2");
    numkit_decimal_result z;
    if (op == 'e') {
        z = numkit_decimal_sub(v, one, p, m);
    } else if (op == 't') {
        numkit_decimal *n = mpfr_signbit(y) ? numkit_decimal_sub(v, one, p, m).value
                                           : numkit_decimal_sub(one, v, p, m).value;
        numkit_decimal *d = numkit_decimal_add(one, v, p, m).value;
        z = numkit_decimal_div(n, d, p, m);
        numkit_decimal_free(n);
        numkit_decimal_free(d);
    } else {
        numkit_decimal *recip = numkit_decimal_div(one, v, p, m).value;
        numkit_decimal *n = (op == 's' ? numkit_decimal_sub : numkit_decimal_add)(v, recip, p, m).value;
        z = numkit_decimal_div(n, two, p, m);
        numkit_decimal_free(recip);
        numkit_decimal_free(n);
    }
    numkit_decimal_free(a);
    numkit_decimal_free(factor);
    numkit_decimal_free(arg);
    numkit_decimal_free(v);
    numkit_decimal_free(one);
    numkit_decimal_free(two);
    return finish(x, z, r);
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
    mpz_set_ui(m, n);
    numkit_decimal *den = integer(m), *one = parse("1");
    mpz_clears(m, root, NULL);
    uint32_t p = work(x);
    numkit_decimal *exponent = numkit_decimal_div(one, den, p, mode(r)).value;
    __mpfr_struct magnitude = *y;
    magnitude._mpfr_sign = 1;
    long shift = n <= LONG_MAX ? y->_mpfr_exp / (long)n : 0;
    magnitude._mpfr_exp -= shift * (long)n;
    numkit_decimal *a = decimal(&magnitude);
    numkit_decimal_result z = numkit_decimal_pow(a, exponent, p, mode(r));
    if (mpfr_signbit(y)) {
        numkit_decimal *prev = z.value, *minus = parse("-1");
        z = numkit_decimal_mul(prev, minus, p, mode(r));
        numkit_decimal_free(prev);
        numkit_decimal_free(minus);
    }
    numkit_decimal_free(a);
    numkit_decimal_free(den);
    numkit_decimal_free(one);
    numkit_decimal_free(exponent);
    return finish_scaled(x, z, r, shift);
}

int mpfr_cbrt(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_rootn_ui(x, y, 3, r); }

static int inverse(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int cosine) {
    if (mpfr_zero_p(y) && !cosine) return mpfr_set(x, y, r);
    if (tiny(x, y)) {
        if (!cosine) return near_value(x, y, y->_mpfr_sign, r);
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
    uint32_t p = work(x);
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

/* These composites deliberately use the adapter's operations, including
 * its rounding and flags at the final precision. Discard internal flags. */
#define RECIPROCAL(name, fn) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        mpfr_flags_t saved = flags; \
        mpfr_t v; \
        mpfr_init2(v, x->_mpfr_prec + 96); \
        mpfr_##fn(v, y, MPFR_RNDN); \
        flags = saved; \
        int t = mpfr_ui_div(x, 1, v, r); \
        mpfr_clear(v); \
        return t; \
    }
RECIPROCAL(cot, tan)
RECIPROCAL(sec, cos)
RECIPROCAL(csc, sin)
RECIPROCAL(coth, tanh)
RECIPROCAL(sech, cosh)
RECIPROCAL(csch, sinh)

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
    if (tiny(x, y)) return near_value(x, y, op == 't' ? y->_mpfr_sign : -y->_mpfr_sign, r);
    if (y->_mpfr_exp < -10000) unsupported("inverse hyperbolic cancellation");
    mpfr_flags_t saved = flags;
    mpfr_prec_t p = x->_mpfr_prec + y->_mpfr_prec + 96;
    if (y->_mpfr_exp < 0) p -= y->_mpfr_exp;
    mpfr_t a, b;
    mpfr_inits2(p, a, b, (mpfr_ptr)0);
    if (op == 't') {
        mpfr_add_ui(a, &mag, 1, MPFR_RNDN);
        mpfr_ui_sub(b, 1, &mag, MPFR_RNDN);
        mpfr_div(a, a, b, MPFR_RNDN);
        mpfr_log(a, a, MPFR_RNDN);
        mpfr_div_2ui(a, a, 1, MPFR_RNDN);
    } else if (y->_mpfr_exp > p) {
        mpfr_log(a, &mag, MPFR_RNDN);
        mpfr_const_log2(b, MPFR_RNDN);
        mpfr_add(a, a, b, MPFR_RNDN);
    } else {
        mpfr_sqr(a, &mag, MPFR_RNDN);
        mpfr_add_si(a, a, op == 'c' ? -1 : 1, MPFR_RNDN);
        mpfr_sqrt(a, a, MPFR_RNDN);
        mpfr_add(a, a, &mag, MPFR_RNDN);
        mpfr_log(a, a, MPFR_RNDN);
    }
    flags = saved;
    int t = mpfr_setsign(x, a, mpfr_signbit(y), r);
    mpfr_clears(a, b, (mpfr_ptr)0);
    return t;
}
int mpfr_asinh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 's'); }
int mpfr_acosh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 'c'); }
int mpfr_atanh(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return inverse_hyperbolic(x, y, r, 't'); }

int mpfr_agm(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr z, mpfr_rnd_t r) {
    if (mpfr_unordered_p(y, z) || mpfr_sgn(y) < 0 || mpfr_sgn(z) < 0 ||
        (mpfr_inf_p(y) && mpfr_zero_p(z)) || (mpfr_inf_p(z) && mpfr_zero_p(y))) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_inf_p(y) || mpfr_inf_p(z)) { mpfr_set_inf(x, 1); return 0; }
    if (mpfr_zero_p(y) || mpfr_zero_p(z)) { mpfr_set_zero(x, 1); return 0; }
    if (mpfr_equal_p(y, z)) return mpfr_set(x, y, r);
    struct environment saved = widen();
    mpfr_t a, b, next;
    mpfr_inits2(x->_mpfr_prec + 96, a, b, next, (mpfr_ptr)0);
    mpfr_set(a, y, MPFR_RNDN);
    mpfr_set(b, z, MPFR_RNDN);
    for (int i = 0; ; ++i) {
        if (i == 80) unsupported("AGM convergence");
        mpfr_add(next, a, b, MPFR_RNDN);
        mpfr_div_2ui(next, next, 1, MPFR_RNDN);
        mpfr_mul(b, a, b, MPFR_RNDN);
        mpfr_sqrt(b, b, MPFR_RNDN);
        if (mpfr_equal_p(next, a) || mpfr_equal_p(next, b)) break;
        mpfr_swap(a, next);
    }
    restore(saved);
    int t = mpfr_set(x, next, r);
    mpfr_clears(a, b, next, (mpfr_ptr)0);
    return t;
}

/* Guarded series for constants absent from the decimal C API. These are
 * finite approximations, without MPFR's correct-rounding guarantee. */
int mpfr_const_euler(mpfr_ptr x, mpfr_rnd_t r) {
    if (x->_mpfr_prec > 4096) unsupported("Euler constant precision");
    mpfr_flags_t saved = flags;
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
    flags = saved;
    int t = mpfr_set(x, num, r);
    mpfr_clears(term, h, num, den, v, (mpfr_ptr)0);
    return t;
}

int mpfr_const_catalan(mpfr_ptr x, mpfr_rnd_t r) {
    if (x->_mpfr_prec > 4096) unsupported("Catalan constant precision");
    mpfr_flags_t saved = flags;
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
    flags = saved;
    int t = mpfr_set(x, sum, r);
    mpfr_clears(term, sum, a, b, (mpfr_ptr)0);
    return t;
}
