/* A shifted logarithm, shifted exponential or erf is linear to working
 * precision at the lower binary exponent limit. Keep the excess binary
 * scale outside Decimal, retaining at least twice the working bits. */
static int linear_at_zero(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, decimal_unary op) {
    uint32_t p = unary_work(x, y);
    if (!mpfr_regular_p(y) || y->_mpfr_exp >= MIN_DYADIC_SHIFT + y->_mpfr_prec)
        return unary(x, y, r, p, op);
    __mpfr_struct m = *y;
    m._mpfr_exp = -8L * p;
    if (m._mpfr_exp <= y->_mpfr_exp) unsupported("linear conversion precision");
    numkit_decimal *a = decimal(&m);
    numkit_decimal_result z = op(a, p, mode(r));
    numkit_decimal_free(a);
    return finish_scaled(x, z, r, y->_mpfr_exp - m._mpfr_exp);
}

static int shifted_log(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int ten) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > MAX_DYADIC_SHIFT) {
        if (y->_mpfr_sign < 0) { mpfr_set_nan(x); return 0; }
        return ten ? mpfr_log10(x, y, r) : mpfr_log2(x, y, r);
    }
    return linear_at_zero(x, y, r, ten ? numkit_decimal_log10p1 : numkit_decimal_log2p1);
}

static int shifted_exp(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int ten) {
    if (mpfr_regular_p(y) && (y->_mpfr_exp > 63 ||
        (y->_mpfr_sign < 0 && mpfr_cmp_si(y, -(ten ? (x->_mpfr_prec / 3 + 2) : x->_mpfr_prec + 2)) < 0))) {
        if (y->_mpfr_sign > 0) return mpfr_overflow(x, r, 1);
        mpfr_t one;
        mpfr_init2(one, 2);
        EXACT_OPERAND(mpfr_set_si(one, -1, MPFR_RNDN));
        int t = near_value(x, one, 1, r);
        mpfr_clear(one);
        return t;
    }
    if (!ten && mpfr_regular_p(y) && mpfr_integer_p(y)) {
        /* For n <= p, 2^-n − 1 is exact at p bits but can require n
         * decimal places. Beyond p+1 bits retain the side of the power. */
        long n = mpfr_get_si(y, MPFR_RNDZ);
        unsigned long magnitude = n < 0 ? 0UL - (unsigned long)n : (unsigned long)n;
        if (magnitude <= (unsigned long)x->_mpfr_prec + 1UL)
            return unary(x, y, r, x->_mpfr_prec + 2, numkit_decimal_exp2m1);
        if (n > 0 && n > emax) return mpfr_overflow(x, r, 1);
        mpfr_t boundary;
        mpfr_init2(boundary, 2);
        EXACT_OPERAND(mpfr_set_si(boundary, n < 0 ? -1 : 1, MPFR_RNDN));
        if (n > 0) boundary->_mpfr_exp = n + 1;
        int t = near_value(x, boundary, n < 0 ? 1 : -1, r);
        mpfr_clear(boundary);
        return t;
    }
    return linear_at_zero(x, y, r, ten ? numkit_decimal_exp10m1 : numkit_decimal_exp2m1);
}

int mpfr_log2p1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return shifted_log(x, y, r, 0); }
int mpfr_log10p1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return shifted_log(x, y, r, 1); }
int mpfr_exp2m1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return shifted_exp(x, y, r, 0); }
int mpfr_exp10m1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { return shifted_exp(x, y, r, 1); }

#include "standalone-origin.inc"

int mpfr_ai(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && y->_mpfr_exp < MIN_DYADIC_SHIFT)
        return origin_limit(x, y, r, ORIGIN_AI, 1);
    return unary(x, y, r, work(x), numkit_decimal_airy_ai);
}

int mpfr_eint(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    /* For u >= 2^62, Ei(u) > exp(u-1)/u overflows even at the largest
     * emax. |Ei(-u)| < exp(-u)/u lies below half the smallest positive
     * value even at the lowest emin, so nearest rounds to negative zero. */
    if (mpfr_regular_p(y) && y->_mpfr_exp >= 63) {
        if (mpfr_signbit(y)) return extreme(x, -1, 0, away(-1, r));
        return mpfr_overflow(x, r, 1);
    }
    if (mpfr_regular_p(y) && y->_mpfr_exp < MIN_DYADIC_SHIFT)
        return origin_limit(x, y, r, ORIGIN_EI, -1);
    return unary(x, y, r, work(x), numkit_decimal_ei);
}

#include "standalone-li2.inc"

int mpfr_li2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > MAX_DYADIC_SHIFT &&
        mpfr_min_prec(y) <= 1 - MIN_DYADIC_SHIFT)
        return large_li2(x, y, r);
    /* Li₂(y) − y is positive and O(y²) near the origin. */
    if (tiny(x, y)) return near_value(x, y, 1, r);
    uint32_t p = unary_work(x, y);
    return unary(x, y, r, p > 128 ? work(x) : p, numkit_decimal_dilog);
}

int mpfr_digamma(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && y->_mpfr_exp - y->_mpfr_prec > MAX_DYADIC_SHIFT) {
        /* At this scale negative arguments are integer poles. The
         * correction to log(y) for positive y is below the guard bits. */
        if (y->_mpfr_sign < 0) { mpfr_set_nan(x); return 0; }
        if (y->_mpfr_exp > x->_mpfr_prec + 128) return mpfr_log(x, y, r);
    }
    if (mpfr_regular_p(y) && y->_mpfr_exp < -x->_mpfr_prec - 4 &&
        (mpfr_min_prec(y) == 1 || tiny(x, y))) {
        /* At zero the correction to −1/y is negative. */
        if (mpfr_min_prec(y) == 1) {
            __mpfr_struct inv = *y;
            inv._mpfr_exp = 2 - y->_mpfr_exp;
            inv._mpfr_sign = -y->_mpfr_sign;
            return near_value(x, &inv, -1, r);
        }
        return mpfr_si_div(x, -1, y, r);
    }
    return unary(x, y, r, work(x), numkit_decimal_digamma);
}

int mpfr_erfc(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > MAX_DYADIC_SHIFT) {
        if (!mpfr_signbit(y)) return extreme(x, 1, 0, away(1, r));
        mpfr_t two;
        mpfr_init2(two, 2);
        EXACT_OPERAND(mpfr_set_ui(two, 2, MPFR_RNDN));
        int t = near_value(x, two, -1, r);
        mpfr_clear(two);
        return t;
    }
    if (mpfr_regular_p(y) && y->_mpfr_exp < -x->_mpfr_prec - 4)
        return near_one(x, -y->_mpfr_sign, r);
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = numkit_decimal_erfc(a, work(x), NUMKIT_ROUNDING_DOWN);
    numkit_decimal_free(a);
    if (z.flags & NUMKIT_STATUS_UNDERFLOW) {
        numkit_decimal_free(z.value);
        return extreme(x, 1, 0, away(1, r));
    }
    return finish(x, z, r);
}

int mpfr_erf(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    if (mpfr_regular_p(y) && y->_mpfr_exp > MAX_DYADIC_SHIFT) {
        mpfr_t bound;
        mpfr_init2(bound, 2);
        EXACT_OPERAND(mpfr_set_si(bound, y->_mpfr_sign, MPFR_RNDN));
        int t = near_value(x, bound, -y->_mpfr_sign, r);
        mpfr_clear(bound);
        return t;
    }
    if (mpfr_regular_p(y) && y->_mpfr_exp < MIN_DYADIC_SHIFT + y->_mpfr_prec)
        return linear_at_zero(x, y, r, numkit_decimal_erf);
    /* Finite arguments approach ±1 from inside. */
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = numkit_decimal_erf(a, work(x), NUMKIT_ROUNDING_DOWN);
    numkit_decimal_free(a);
    return finish(x, z, r);
}

/* For tiny y, 0 < |y/2| - |J1(y)| < |y|^3/16 by the alternating
 * series. Keep the correction's direction on the exact half, including
 * below emin. There is only one rounding and range check in near_value. */
static int tiny_j1(mpfr_ptr x, long n, mpfr_srcptr y, mpfr_rnd_t r) {
    _Static_assert(-EXP_LIMIT - 1 > __MPFR_EXP_INF, "regular half");
    _Static_assert(-EXP_LIMIT - 1 - 1000000 - 3 > LONG_MIN, "sticky shift");
    if (y->_mpfr_exp < -EXP_LIMIT) unsupported("Bessel input exponent");
    __mpfr_struct half = *y;
    half._mpfr_exp--;
    if (n < 0) half._mpfr_sign = -half._mpfr_sign;
    return near_value(x, &half, -half._mpfr_sign, r);
}

/* For m = |n| > 0 and 2^(2e-2) <= 2^k <= m, J_m(|y|) is strictly
 * between zero and (|y|/2)^m/m! < 2^(m(e+1-k)). If that bound is
 * at most half the minimum, the exact result rounds to zero in nearest. */
static int jn_below_half(mpfr_srcptr y, unsigned long m) {
    if (!m || !mpfr_regular_p(y)) return 0;
    int k = GMP_NUMB_BITS - 1 - __builtin_clzl(m);
    __int128 e = y->_mpfr_exp;
    return 2 * e - 2 <= k && (e + 1 - k) * m <= (__int128)emin - 2;
}

/* MPFR uses a signed long for the order. Reject it before narrowing. */
static int bessel(mpfr_ptr x, long n, mpfr_srcptr y, mpfr_rnd_t r, int second) {
    if (!second && tiny(x, y) && y->_mpfr_exp < MIN_DYADIC_SHIFT) {
        /* The alternating series gives 0 < 1 - J0(y) < y²/4. */
        if (n == 0) return near_one(x, -1, r);
        if (n == 1 || n == -1) return tiny_j1(x, n, y, r);
    }
    if (!second && mpfr_inf_p(y)) { mpfr_set_zero(x, 1); return 0; }
    /* The unsigned magnitude is valid even for LONG_MIN. */
    unsigned long m = n < 0 ? 0UL - (unsigned long)n : (unsigned long)n;
    if (!second && jn_below_half(y, m)) {
        int sign = (m & 1) && ((n < 0) != (y->_mpfr_sign < 0)) ? -1 : 1;
        return extreme(x, sign, 0, away(sign, r));
    }
    if (n < INT32_MIN || n > INT32_MAX) unsupported("Bessel order");
    if (second && mpfr_regular_p(y) && y->_mpfr_exp < MIN_DYADIC_SHIFT) {
        if (mpfr_signbit(y)) { mpfr_set_nan(x); return 0; }
        if (!n) return origin_limit(x, y, r, ORIGIN_Y0, -1);
        if (n == 1 || n == -1) return origin_limit(x, y, r, ORIGIN_Y1, -(int)n);
    }
    numkit_decimal *a = decimal(y);
    numkit_decimal_result z = (second ? numkit_decimal_bessel_y : numkit_decimal_bessel_j)(
        a, (int32_t)n, work(x), mode(r));
    numkit_decimal_free(a);
    return finish(x, z, r);
}

#define BESSEL(kind, second) \
    int mpfr_##kind##n(mpfr_ptr x, long n, mpfr_srcptr y, mpfr_rnd_t r) { \
        return bessel(x, n, y, r, second); \
    } \
    int mpfr_##kind##0(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        return bessel(x, 0, y, r, second); \
    } \
    int mpfr_##kind##1(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        return bessel(x, 1, y, r, second); \
    }
BESSEL(j, 0)
BESSEL(y, 1)
#undef BESSEL

/* Rust gamma uses its exact factorial path for positive integer inputs. */
int mpfr_fac_ui(mpfr_ptr x, unsigned long n, mpfr_rnd_t r) {
    mpfr_t argument;
    mpfr_init2(argument, 65);
    EXACT_OPERAND(mpfr_set_ui(argument, n, MPFR_RNDN));
    EXACT_OPERAND(mpfr_add_ui(argument, argument, 1, MPFR_RNDN));
    int t = mpfr_gamma(x, argument, r);
    mpfr_clear(argument);
    return t;
}
