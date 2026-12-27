/* Test-only adapter for software that inspects MPFR limbs, uses MPFR
 * macros, or constructs stack-backed values. Use the installed header for
 * the layout and declarations only. The linker must never load libmpfr. */
#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>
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

static _Thread_local mpfr_flags_t flags;
static _Thread_local mpfr_prec_t precision = 53;
static _Thread_local mpfr_rnd_t rounding = MPFR_RNDN;
static _Thread_local mpfr_exp_t emin = MPFR_EMIN_DEFAULT, emax = MPFR_EMAX_DEFAULT;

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
    if (mpfr_regular_p(x) && (x->_mpfr_exp < emin || x->_mpfr_exp > emax))
        return mpfr_set(x, x, r);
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
        mpfr_set_##name##_2exp(tmp, y, e, MPFR_RNDN); \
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
    mpfr_set_d(tmp, y, MPFR_RNDN);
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
int mpfr_strtofr(mpfr_ptr x, const char *s, char **end, int base, mpfr_rnd_t r) {
    if (end) *end = (char *)s;
    while (isspace((unsigned char)*s)) ++s;
    int sign = *s == '-' ? -1 : 1;
    if (*s == '-' || *s == '+') ++s;
    const char *special[] = {"@nan@", "@inf@", "nan", "infinity", "inf"};
    for (size_t i = 0; i < 5; ++i) {
        size_t len = strlen(special[i]);
        if (!strncasecmp(s, special[i], len)) {
            if (i == 0 || i == 2) mpfr_set_nan(x);
            else mpfr_set_inf(x, sign);
            if (end) *end = (char *)s + len;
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
    if (base == 2) {
        if (__builtin_add_overflow(binary, scale, &binary)) unsupported("binary exponent");
    } else {
        if (scale < -100000 || scale > 100000) unsupported("input exponent");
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
    case MPFR_RNDN: return NUMKIT_ROUNDING_HALF_EVEN;
    case MPFR_RNDZ: return NUMKIT_ROUNDING_DOWN;
    case MPFR_RNDU: return NUMKIT_ROUNDING_CEILING;
    case MPFR_RNDD: return NUMKIT_ROUNDING_FLOOR;
    case MPFR_RNDA: return NUMKIT_ROUNDING_UP;
    default: unsupported("rounding mode");
    }
}

static int finish(mpfr_ptr x, numkit_decimal_result z, mpfr_rnd_t r) {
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
        t = store(x, n, d, 0, sign, r);
        mpz_clears(n, d, NULL);
    }
    }
    numkit_decimal_free(v);
    return t;
}

static uint32_t work(mpfr_srcptr x) {
    return (uint32_t)((x->_mpfr_prec * 30103 + 99999) / 100000 + 32);
}

#define UNARY(name, digits) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        numkit_decimal *a = decimal(y); \
        numkit_decimal_result z = numkit_decimal_##name(a, digits, mode(r)); \
        numkit_decimal_free(a); \
        return finish(x, z, r); \
    }
#define BINARY(name, op, digits) \
    int mpfr_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) { \
        numkit_decimal *a = decimal(y), *b = decimal(w); \
        numkit_decimal_result z = numkit_decimal_##op(a, b, digits, mode(r)); \
        numkit_decimal_free(a); \
        numkit_decimal_free(b); \
        return finish(x, z, r); \
    }
UNARY(sqrt, 2 * x->_mpfr_prec + 32)
UNARY(exp, work(x))
UNARY(log, work(x))
UNARY(sin, work(x))
UNARY(cos, work(x))
BINARY(add, add, NUMKIT_MAX_PRECISION)
BINARY(sub, sub, NUMKIT_MAX_PRECISION)
BINARY(mul, mul, NUMKIT_MAX_PRECISION)
BINARY(div, div, 2 * x->_mpfr_prec + 32)
BINARY(fmod, rem, NUMKIT_MAX_PRECISION)
BINARY(pow, pow, 2 * x->_mpfr_prec + 32)
BINARY(atan2, atan2, work(x))

int mpfr_sqr(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return mpfr_mul(x, y, y, r); }

int mpfr_fma(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_srcptr u, mpfr_rnd_t r) {
    numkit_decimal *a = decimal(y), *b = decimal(w), *c = decimal(u);
    numkit_decimal_result z = numkit_decimal_fma(a, b, c, NUMKIT_MAX_PRECISION, mode(r));
    numkit_decimal_free(a);
    numkit_decimal_free(b);
    numkit_decimal_free(c);
    return finish(x, z, r);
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
    mpfr_set_ui(tmp, y, MPFR_RNDN);
    int t = mpfr_sqrt(x, tmp, r);
    mpfr_clear(tmp);
    return t;
}

#define MIX(op, name, type, digits) \
    int mpfr_##op##_##name(mpfr_ptr x, mpfr_srcptr y, type v, mpfr_rnd_t r) { \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        mpfr_set_##name(tmp, v, MPFR_RNDN); \
        int t = mpfr_##op(x, y, tmp, r); \
        mpfr_clear(tmp); \
        return t; \
    }
#define LEFT(op, name, type, digits) \
    int mpfr_##name##_##op(mpfr_ptr x, type v, mpfr_srcptr y, mpfr_rnd_t r) { \
        mpfr_t tmp; \
        mpfr_init2(tmp, digits); \
        mpfr_set_##name(tmp, v, MPFR_RNDN); \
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
