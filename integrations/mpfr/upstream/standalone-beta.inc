/* Exact cases of MPFR's complete beta in the standalone test adapter. */
static int beta_invalid(mpfr_ptr out) {
    mpfr_set_nan(out);
    return 0;
}

/* Parity of floor(|x|), even when the exponent is too large for a
 * conversion to an integer. Only the bit at the units place matters. */
static int beta_odd(mpfr_srcptr x) {
    long e = x->_mpfr_exp;
    if (e <= 0 || e > x->_mpfr_prec) return 0;
    size_t bit = 64 * limbs(x->_mpfr_prec) - e;
    return (x->_mpfr_d[bit / 64] >> (bit % 64)) & 1;
}

static int beta_infinite(mpfr_ptr out, mpfr_srcptr inf, mpfr_srcptr x) {
    if (mpfr_signbit(inf)) {
        if (mpfr_sgn(x) <= 0 || !mpfr_integer_p(x)) return beta_invalid(out);
        mpfr_set_zero(out, beta_odd(x) ? -1 : 1);
    } else if (mpfr_sgn(x) > 0) {
        mpfr_set_zero(out, 1);
    } else {
        if (mpfr_inf_p(x) || mpfr_integer_p(x)) return beta_invalid(out);
        mpfr_set_inf(out, beta_odd(x) ? -1 : 1);
    }
    return 0;
}

/* Write a nonzero dyadic as an odd signed integer times a power of two. */
static long beta_dyadic(mpz_ptr m, mpfr_srcptr x) {
    long e = unpack(m, x);
    mp_bitcnt_t zeros = mpz_scan1(m, 0);
    mpz_tdiv_q_2exp(m, m, zeros);
    if (mpfr_signbit(x)) mpz_neg(m, m);
    return e + (long)zeros;
}

/* Neither argument is integral. Unequal reduced denominators cannot
 * cancel to an integer. Equal ones require only a significand addition,
 * even for arguments near the minimum MPFR exponent. */
static int beta_sum_pole(mpfr_srcptr a, mpfr_srcptr b) {
    mpz_t x, y;
    mpz_inits(x, y, NULL);
    long e = beta_dyadic(x, a);
    int pole = 0;
    if (e == beta_dyadic(y, b)) {
        mpz_add(x, x, y);
        pole = mpz_sgn(x) == 0 || (mpz_sgn(x) < 0 &&
               (long)mpz_sizeinbase(x, 2) > -e && mpz_divisible_2exp_p(x, -e));
    }
    mpz_clears(x, y, NULL);
    return pole;
}

/* Keep the exponent separate for B(x, 1), including sparse inputs. */
static int beta_reciprocal(mpfr_ptr out, mpfr_srcptr x, mpfr_rnd_t r) {
    mpz_t n, d;
    mpz_init_set_ui(n, 1);
    mpz_init(d);
    long e = unpack(d, x);
    int t = store(out, n, d, -e, x->_mpfr_sign, r);
    mpz_clears(n, d, NULL);
    return t;
}

/* For a positive integer n, B(x,n) = (n-1)! / product(x+k, k=0..n-1).
 * All factors have the same power-of-two denominator. Round only the
 * final ratio, with no intermediate MPFR exponent or precision limits. */
static int beta_integer(mpfr_ptr out, mpfr_srcptr x, mpfr_srcptr count, mpfr_rnd_t r) {
    if (mpfr_signbit(x) && mpfr_integer_p(x)) {
        int cmp = mpfr_cmpabs(x, count);
        if (cmp < 0) return beta_invalid(out);
        /* Stock MPFR 4.2.1 chooses +1/n at the joint pole B(-n,n). */
        if (!cmp) return beta_reciprocal(out, count, r);
    }
    if (!mpfr_cmp_ui(count, 1)) return beta_reciprocal(out, x, r);
    if (mpfr_cmp_ui(count, 4096) > 0) unsupported("beta factor count");
    unsigned long n = mpfr_get_ui(count, MPFR_RNDN);
    mpz_t m, step, numerator, denominator;
    mpz_inits(m, step, numerator, denominator, NULL);
    long e = beta_dyadic(m, x);
    long scale = e < 0 ? -e : 0;
    /* Every k is below 2^12. Reserve one carry bit in each factor and
     * cap the full product before any shift by an input exponent. */
    long limit = 1000000 / (long)n - 1;
    if (12 + scale > limit || x->_mpfr_exp + scale > limit)
        unsupported("beta product bits");
    if (e > 0) mpz_mul_2exp(m, m, e);
    mpz_setbit(step, scale);
    mpz_set_ui(denominator, 1);
    for (unsigned long k = 0; k < n; ++k) {
        mpz_mul(denominator, denominator, m);
        mpz_add(m, m, step);
    }
    int sign = mpz_sgn(denominator);
    mpz_abs(denominator, denominator);
    mpz_fac_ui(numerator, n - 1);
    int t = store(out, numerator, denominator, scale * (long)n, sign, r);
    mpz_clears(m, step, numerator, denominator, NULL);
    return t;
}

int mpfr_beta(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    if (mpfr_nan_p(a) || mpfr_nan_p(b)) return beta_invalid(out);
    if (mpfr_inf_p(a)) return beta_infinite(out, a, b);
    if (mpfr_inf_p(b)) return beta_infinite(out, b, a);
    if (mpfr_zero_p(a) || mpfr_zero_p(b)) {
        mpfr_srcptr zero = mpfr_zero_p(a) ? a : b;
        mpfr_srcptr other = zero == a ? b : a;
        if (mpfr_zero_p(other) ? mpfr_signbit(other) != mpfr_signbit(zero)
                               : mpfr_signbit(other) && mpfr_integer_p(other))
            return beta_invalid(out);
        flags |= MPFR_FLAGS_DIVBY0;
        mpfr_set_inf(out, zero->_mpfr_sign);
        return 0;
    }
    int ai = mpfr_integer_p(a), bi = mpfr_integer_p(b);
    int ap = ai && !mpfr_signbit(a), bp = bi && !mpfr_signbit(b);
    if (ap && (!bp || mpfr_cmp(a, b) <= 0)) return beta_integer(out, b, a, r);
    if (bp) return beta_integer(out, a, b, r);
    if (ai || bi) return beta_invalid(out);
    if (beta_sum_pole(a, b)) {
        mpfr_set_zero(out, 1);
        return 0;
    }
    unsupported("beta nonintegral pair");
}
