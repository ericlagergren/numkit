/* Arithmetic lives in numkit. GMP, already required by gawk for integers,
 * supplies integer shifts and division for the binary rounding boundary. */
#include "mpfr.h"
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == sizeof(intmax_t), "this experiment targets LP64");
enum { TAG_NAN = -1, TAG_NUMBER = -2 };
static _Thread_local long precision = 53;
static _Thread_local long emin = MPFR_EMIN_DEFAULT, emax = MPFR_EMAX_DEFAULT;
static _Thread_local int rounding = MPFR_RNDN;

void mpfr_set_default_prec(long p) { precision = p; }
void mpfr_set_default_rounding_mode(int mode) { rounding = mode; }
int mpfr_get_default_rounding_mode(void) { return rounding; }
int mpfr_set_emin(long e) {
    emin = e;
    return 0;
}
int mpfr_set_emax(long e) {
    emax = e;
    return 0;
}

static numkit_decimal *parse(const char *s) { return numkit_decimal_parse(s, strlen(s)).value; }

static char *text(const numkit_decimal *x) {
    size_t n = numkit_decimal_format(x, NULL, 0);
    char *s = malloc(n + 1);
    if (!s || !n || numkit_decimal_format(x, s, n + 1) != n)
        abort();
    return s;
}

void mpfr_init2(mpfr_ptr x, long p) {
    if (p < MPFR_PREC_MIN || p > MPFR_PREC_MAX)
        abort();
    x->tag = TAG_NAN;
    x->prec = p;
    x->value = parse("NaN");
}

void mpfr_init(mpfr_ptr x) { mpfr_init2(x, precision); }
void mpfr_clear(mpfr_ptr x) { numkit_decimal_free(x->value); }
void mpfr_set_prec(mpfr_ptr x, long p) {
    mpfr_clear(x);
    mpfr_init2(x, p);
}
long mpfr_get_prec(mpfr_srcptr x) { return x->prec; }
int mpfr_signbit(mpfr_srcptr x) { return numkit_decimal_is_negative(x->value); }
static int tag_of(mpfr_srcptr x) {
    /* gawk 5.3.2 mpg_cmp_as_numbers calls this on BOTH members of
     * its integer/float union. Inspect only a common initialized prefix.
     * A GMP allocation count cannot be negative. */
    _Static_assert(offsetof(__mpz_struct, _mp_alloc) == 0, "GMP allocation prefix");
    _Static_assert(sizeof(((__mpz_struct *)0)->_mp_alloc) == sizeof(int), "GMP int");
    int tag;
    memcpy(&tag, x, sizeof tag);
    return tag;
}
int mpfr_nan_p(mpfr_srcptr x) { return tag_of(x) == TAG_NAN; }
int mpfr_zero_p(mpfr_srcptr x) {
    int c = numkit_decimal_class(x->value);
    return c == NUMKIT_CLASS_NEGATIVE_ZERO || c == NUMKIT_CLASS_POSITIVE_ZERO;
}
int mpfr_inf_p(mpfr_srcptr x) {
    int c = numkit_decimal_class(x->value);
    return c == NUMKIT_CLASS_NEGATIVE_INFINITY || c == NUMKIT_CLASS_POSITIVE_INFINITY;
}
int mpfr_number_p(mpfr_srcptr x) { return !mpfr_inf_p(x) && !mpfr_nan_p(x); }
int mpfr_sgn(mpfr_srcptr x) {
    return mpfr_nan_p(x) || mpfr_zero_p(x) ? 0 : mpfr_signbit(x) ? -1 : 1;
}

static numkit_decimal *integer(mpz_srcptr z) {
    char *s = malloc(mpz_sizeinbase(z, 10) + 2);
    if (!s)
        abort();
    numkit_decimal *v = parse(mpz_get_str(s, 10, z));
    free(s);
    return v;
}

int mpfr_cmp(mpfr_srcptr x, mpfr_srcptr y) {
    int order = numkit_decimal_compare(x->value, y->value).value;
    return order == NUMKIT_ORDER_UNORDERED ? 0 : order;
}
int mpfr_cmp_z(mpfr_srcptr x, mpz_srcptr y) {
    nk_float tmp = {TAG_NUMBER, integer(y), 0};
    int result = mpfr_cmp(x, &tmp);
    mpfr_clear(&tmp);
    return result;
}

/* Decode a finite nonzero magnitude n/d. Bound work before expanding an
 * exponent supplied by the input. Return a range direction if too large. */
static int ratio(mpz_ptr n, mpz_ptr d, mpfr_srcptr x) {
    char *s = text(x->value);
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
    if (adjusted > MPFR_EMAX_DEFAULT || adjusted < MPFR_EMIN_DEFAULT) {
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

/* Round a positive ratio once, consuming the scratch integers' values.
 * MPFR clients such as FLINT also supply ratios directly. */
static int round_ratio(mpfr_ptr out, mpz_ptr n, mpz_ptr d, int neg, int range, int mode,
                       int prior, long min_shift, long max_exp) {
    numkit_decimal *v;
    int result = prior;
    mpz_t bound;
    mpz_init(bound);
    long exp = (long)mpz_sizeinbase(n, 2) - (long)mpz_sizeinbase(d, 2);
    if (!range) {
        if (exp >= 0) {
            mpz_mul_2exp(bound, d, exp);
            if (mpz_cmp(n, bound) >= 0)
                exp++;
        } else {
            mpz_mul_2exp(bound, n, -exp);
            if (mpz_cmp(bound, d) >= 0)
                exp++;
        }
    }
    long shift = exp - out->prec;
    if (shift < min_shift)
        shift = min_shift;
    if (!range && exp <= max_exp) {
        if (shift < 0)
            mpz_mul_2exp(n, n, -shift);
        else
            mpz_mul_2exp(d, d, shift);
        result = quotient(n, d, neg, mode, prior);
        if (mpz_sgn(n))
            exp = shift + (long)mpz_sizeinbase(n, 2);
    }
    int away = mode == MPFR_RNDA || mode == (neg ? MPFR_RNDD : MPFR_RNDU);
    if (range > 0 || exp > max_exp) {
        int inf = away || mode == MPFR_RNDN;
        if (inf) {
            v = parse(neg ? "-Infinity" : "Infinity");
        } else {
            mpz_set_ui(n, 0);
            mpz_setbit(n, out->prec);
            mpz_sub_ui(n, n, 1);
            v = dyadic(n, max_exp - out->prec, neg);
        }
        result = (inf != neg) ? 1 : -1;
    } else if (range < 0) {
        mpz_set_ui(n, away);
        v = dyadic(n, min_shift, neg);
        result = (away != neg) ? 1 : -1;
    } else {
        v = dyadic(n, shift, neg);
    }
    mpz_clear(bound);
    mpfr_clear(out);
    out->value = v;
    out->tag = TAG_NUMBER;
    return result;
}

/* Consume an owned temporary only after computing the result. This also
 * works when the destination aliases either operand. */
static int finish(mpfr_ptr out, numkit_decimal *v, int mode, int prior, long min_shift,
                  long max_exp) {
    nk_float tmp = {numkit_decimal_class(v) <= NUMKIT_CLASS_QUIET_NAN ? TAG_NAN : TAG_NUMBER, v,
                    out->prec};
    if (!mpfr_number_p(&tmp) || mpfr_zero_p(&tmp)) {
        mpfr_clear(out);
        *out = tmp;
        return prior;
    }
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    int range = ratio(n, d, &tmp);
    int result = round_ratio(out, n, d, mpfr_signbit(&tmp), range, mode, prior, min_shift, max_exp);
    mpz_clears(n, d, NULL);
    mpfr_clear(&tmp);
    return result;
}

static int assign(mpfr_ptr out, numkit_decimal *v, int mode) {
    return finish(out, v, mode, 0, emin - 1, emax);
}

int mpfr_check_range(mpfr_ptr x, int t, int mode) {
    return finish(x, numkit_decimal_clone(x->value), mode, t, emin - 1, emax);
}

int mpfr_subnormalize(mpfr_ptr x, int t, int mode) {
    /* check_range already applied the minimum subnormal spacing. */
    (void)x;
    (void)mode;
    return t;
}

int mpfr_set(mpfr_ptr out, mpfr_srcptr x, int mode) {
    return assign(out, numkit_decimal_clone(x->value), mode);
}
int mpfr_set_z(mpfr_ptr out, mpz_srcptr z, int mode) { return assign(out, integer(z), mode); }
int mpfr_init_set(mpfr_ptr out, mpfr_srcptr x, int mode) {
    mpfr_init(out);
    return mpfr_set(out, x, mode);
}

static _Thread_local int nanflag;
void mpfr_set_nanflag(void) { nanflag = 1; }
int mpfr_nanflag_p(void) { return nanflag; }
void mpfr_clear_nanflag(void) { nanflag = 0; }
void mpfr_set_nan(mpfr_ptr out) {
    mpfr_set_prec(out, out->prec);
    mpfr_set_nanflag();
}

void mpfr_swap(mpfr_ptr x, mpfr_ptr y) {
    nk_float tmp = *x;
    *x = *y;
    *y = tmp;
}

int mpfr_set_si(mpfr_ptr out, long x, int mode) {
    mpz_t z;
    mpz_init_set_si(z, x);
    int result = mpfr_set_z(out, z, mode);
    mpz_clear(z);
    return result;
}

int mpfr_set_ui(mpfr_ptr out, unsigned long x, int mode) {
    mpz_t z;
    mpz_init_set_ui(z, x);
    int result = mpfr_set_z(out, z, mode);
    mpz_clear(z);
    return result;
}

int mpfr_set_q(mpfr_ptr out, mpq_srcptr q, int mode) {
    if (!mpq_sgn(q))
        return mpfr_set_ui(out, 0, mode);
    mpz_t n, d;
    mpz_init(n);
    mpz_abs(n, mpq_numref(q));
    mpz_init_set(d, mpq_denref(q));
    int result = round_ratio(out, n, d, mpq_sgn(q) < 0, 0, mode, 0, emin - 1, emax);
    mpz_clears(n, d, NULL);
    return result;
}

void mpfr_get_q(mpq_ptr q, mpfr_srcptr x) {
    if (!mpfr_number_p(x) || mpfr_zero_p(x)) {
        mpq_set_ui(q, 0, 1);
        return;
    }
    if (ratio(mpq_numref(q), mpq_denref(q), x))
        abort();
    if (mpfr_signbit(x))
        mpq_neg(q, q);
    mpq_canonicalize(q);
}

int mpfr_set_d(mpfr_ptr out, double x, int mode) {
    /* awkgram.y negates a literal integer zero by clearing the mpz
     * and calling set_d on that union without first calling init. */
    if (tag_of(out) >= 0)
        mpfr_init(out);
    if (!isfinite(x))
        return assign(out, parse(isnan(x) ? "NaN" : x < 0 ? "-Inf" : "Inf"), mode);
    int exp;
    double frac = frexp(fabs(x), &exp);
    mpz_t m;
    mpz_init_set_d(m, ldexp(frac, DBL_MANT_DIG));
    numkit_decimal *v = dyadic(m, exp - DBL_MANT_DIG, !!signbit(x));
    mpz_clear(m);
    return assign(out, v, mode);
}

int mpfr_strtofr(mpfr_ptr out, const char *s, char **end, int base, int mode) {
    /* Use libc only to locate the end of the decimal prefix in the C
     * locale. Parse the original characters, never the rounded double. */
    char *tail;
    int saved = errno;
    (void)strtod(s, &tail);
    errno = saved;
    if (end)
        *end = tail;
    if (tail == s)
        return assign(out, parse("0"), mode);
    while (isspace((unsigned char)*s))
        s++;
    if (base != 0 && base != 10)
        return assign(out, parse("NaN"), mode);
    return assign(out, numkit_decimal_parse(s, (size_t)(tail - s)).value, mode);
}

int mpfr_setsign(mpfr_ptr out, mpfr_srcptr x, int sign, int mode) {
    if (!!sign == mpfr_signbit(x))
        return mpfr_set(out, x, mode);
    char *s = text(x->value);
    size_t len = strlen(s);
    char *opposite = malloc(len + 2);
    if (!opposite)
        abort();
    if (*s == '-')
        memcpy(opposite, s + 1, len);
    else {
        opposite[0] = '-';
        memcpy(opposite + 1, s, len + 1);
    }
    numkit_decimal *v = parse(opposite);
    free(opposite);
    free(s);
    return assign(out, v, mode);
}
int mpfr_neg(mpfr_ptr out, mpfr_srcptr x, int mode) {
    return mpfr_setsign(out, x, !mpfr_signbit(x), mode);
}

int mpfr_get_z(mpz_ptr z, mpfr_srcptr x, int mode) {
    if (!mpfr_sgn(x) || !mpfr_number_p(x)) {
        mpz_set_ui(z, 0);
        return 0;
    }
    mpz_t d;
    mpz_init(d);
    if (ratio(z, d, x))
        abort();
    int neg = mpfr_signbit(x);
    int result = quotient(z, d, neg, mode, 0);
    if (neg)
        mpz_neg(z, z);
    mpz_clear(d);
    return result;
}

#define GETTER(type, name, expr)                                                                   \
    type name(mpfr_srcptr x, int mode) {                                                           \
        mpz_t z;                                                                                   \
        mpz_init(z);                                                                               \
        (void)mpfr_get_z(z, x, mode);                                                              \
        type value = (expr);                                                                       \
        mpz_clear(z);                                                                              \
        return value;                                                                              \
    }

GETTER(long, mpfr_get_si,
       mpz_fits_slong_p(z) ? mpz_get_si(z)
       : mpz_sgn(z) < 0    ? LONG_MIN
                           : LONG_MAX)
GETTER(unsigned long, mpfr_get_ui,
       mpz_sgn(z) < 0        ? 0
       : mpz_fits_ulong_p(z) ? mpz_get_ui(z)
                             : ULONG_MAX)
GETTER(int, mpfr_fits_intmax_p, mpfr_number_p(x) && mpz_fits_slong_p(z))

int mpfr_integer_p(mpfr_srcptr x) {
    mpz_t z;
    mpz_init(z);
    int yes = mpfr_number_p(x) && !mpfr_get_z(z, x, MPFR_RNDZ);
    mpz_clear(z);
    return yes;
}

double mpfr_get_d(mpfr_srcptr x, int mode) {
    nk_float tmp;
    mpfr_init2(&tmp, DBL_MANT_DIG);
    /* Resolve directed overflow before strtod applies its own rounding mode. */
    finish(&tmp, numkit_decimal_clone(x->value), mode, 0, DBL_MIN_EXP - DBL_MANT_DIG, DBL_MAX_EXP);
    char *s = text(tmp.value);
    double d = strtod(s, NULL);
    free(s);
    mpfr_clear(&tmp);
    return d;
}

int mpfr_urandomb(mpfr_ptr out, gmp_randstate_t state) {
    mpz_t m;
    mpz_init(m);
    mpz_urandomb(m, state, out->prec);
    numkit_decimal *v = dyadic(m, -out->prec, 0);
    mpz_clear(m);
    mpfr_clear(out);
    out->value = v;
    out->tag = TAG_NUMBER;
    return 0;
}

/* Estimate decimal work precision from the binary destination, including
 * guard digits. This is not a proof of correct rounding near a midpoint. */
static uint32_t work(mpfr_ptr out) { return (uint32_t)((out->prec * 30103 + 99999) / 100000 + 32); }

/* A dyadic near one can need roughly p DECIMAL places to terminate.
 * Leave room for an exact quotient or root before directed rounding. */
static uint32_t algebraic(mpfr_ptr out) { return (uint32_t)(2 * out->prec + 32); }

#define UNARY(name, op, digits)                                                                    \
    int mpfr_##name(mpfr_ptr out, mpfr_srcptr x, int mode) {                                       \
        return assign(out, numkit_decimal_##op(x->value, digits, mode).value, mode);               \
    }

#define BINARY(name, op, digits)                                                                   \
    int mpfr_##name(mpfr_ptr out, mpfr_srcptr x, mpfr_srcptr y, int mode) {                        \
        numkit_decimal_result r = numkit_decimal_##op(x->value, y->value, digits, mode);           \
        return assign(out, r.value, mode);                                                         \
    }

UNARY(sqrt, sqrt, algebraic(out))
UNARY(log, log, work(out))
UNARY(exp, exp, work(out))
UNARY(sin, sin, work(out))
UNARY(cos, cos, work(out))
BINARY(add, add, NUMKIT_MAX_PRECISION)
BINARY(sub, sub, NUMKIT_MAX_PRECISION)
BINARY(mul, mul, NUMKIT_MAX_PRECISION)
BINARY(div, div, algebraic(out))
int mpfr_pow(mpfr_ptr out, mpfr_srcptr x, mpfr_srcptr y, int mode) {
    /* MPFR defines even 0^0 and NaN^0 to be one. */
    if (mpfr_zero_p(y))
        return assign(out, parse("1"), mode);
    numkit_decimal_result r = numkit_decimal_pow(x->value, y->value, algebraic(out), mode);
    return assign(out, r.value, mode);
}
BINARY(fmod, rem, NUMKIT_MAX_PRECISION)
BINARY(atan2, atan2, work(out))

#define MIXED(name, op)                                                                            \
    int mpfr_##name(mpfr_ptr out, mpfr_srcptr x, mpz_srcptr z, int mode) {                         \
        nk_float tmp = {TAG_NUMBER, integer(z), 0};                                                \
        int t = mpfr_##op(out, x, &tmp, mode);                                                     \
        mpfr_clear(&tmp);                                                                          \
        return t;                                                                                  \
    }
MIXED(add_z, add)
MIXED(sub_z, sub)
MIXED(mul_z, mul)
MIXED(pow_z, pow)

int mpfr_z_sub(mpfr_ptr out, mpz_srcptr z, mpfr_srcptr x, int mode) {
    nk_float tmp = {TAG_NUMBER, integer(z), 0};
    int t = mpfr_sub(out, &tmp, x, mode);
    mpfr_clear(&tmp);
    return t;
}
int mpfr_add_si(mpfr_ptr out, mpfr_srcptr x, long n, int mode) {
    mpz_t z;
    mpz_init_set_si(z, n);
    int t = mpfr_add_z(out, x, z, mode);
    mpz_clear(z);
    return t;
}
