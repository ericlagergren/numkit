/* Complete beta in the standalone test adapter. */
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

static void beta_div(mpz_ptr n, mpz_srcptr d, int upper) {
    if (upper) mpz_cdiv_q(n, n, d);
    else mpz_fdiv_q(n, n, d);
}

static void beta_ratio(mpz_ptr n, mpz_ptr d, numkit_decimal_result z) {
    if (!z.value || z.flags & ~(NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) ||
        numkit_decimal_class(z.value) != NUMKIT_CLASS_POSITIVE_NORMAL ||
        ratio(n, d, z.value) || mpz_sgn(n) <= 0)
        unsupported("beta series scale");
    numkit_decimal_free(z.value);
}

/* Integrate from 0 to 1/2. Inputs A and B represent a and b in units
 * 1/S where S = 2^bits. With c_0 = 1 and c_k/c_(k-1) = (k-b)/(2k),
 * the integral is 2^-a times sum c_k/(a+k). Every term is positive.
 * The tail after k = bits is below sum_{k>bits} 2^-k = 1/S. */
static void beta_half(mpz_ptr sum, mpz_srcptr A, mpz_srcptr B, long bits,
                      mpz_srcptr log_n, mpz_srcptr log_d, uint32_t places, int upper) {
    mpz_t unit, c, step, n, d;
    mpz_inits(unit, c, step, n, d, NULL);
    mpz_setbit(unit, bits);
    mpz_set(c, unit);
    mpz_mul_2exp(sum, c, bits);
    beta_div(sum, A, upper);
    for (long k = 1; k <= bits; ++k) {
        mpz_add(step, step, unit);
        mpz_sub(n, step, B);
        mpz_mul(c, c, n);
        mpz_mul_2exp(d, step, 1);
        beta_div(c, d, upper);
        mpz_mul_2exp(n, c, bits);
        mpz_add(d, step, A);
        beta_div(n, d, upper);
        mpz_add(sum, sum, n);
    }
    if (upper) mpz_add_ui(sum, sum, 1);

    /* Negation reverses the bound. Both log(2) and A log(2) use the
     * opposite direction before exp is evaluated on the exact dyadic. */
    mpz_mul(n, A, log_n);
    beta_div(n, log_d, !upper);
    numkit_decimal *arg = dyadic(n, -bits, 1);
    beta_ratio(n, d, numkit_decimal_exp(arg, places,
        upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR));
    numkit_decimal_free(arg);
    mpz_mul(sum, sum, n);
    beta_div(sum, d, upper);
    mpz_clears(unit, c, step, n, d, NULL);
}

static int beta_unit_bound(mpfr_ptr out, mpz_srcptr A, mpz_srcptr B,
                           long bits, int upper, mpfr_rnd_t r) {
    uint32_t places = (uint32_t)(bits * 30103 / 100000 + 10);
    mpz_t n, d, left, right;
    mpz_inits(n, d, left, right, NULL);
    numkit_decimal *two = parse("2");
    beta_ratio(n, d, numkit_decimal_log(two, places,
        upper ? NUMKIT_ROUNDING_FLOOR : NUMKIT_ROUNDING_CEILING));
    numkit_decimal_free(two);
    beta_half(left, A, B, bits, n, d, places, upper);
    beta_half(right, B, A, bits, n, d, places, upper);
    mpz_add(left, left, right);
    int t = store_integer(out, left, -bits, 1, r);
    mpz_clears(n, d, left, right, NULL);
    return t;
}

static int beta_unit(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t r) {
    mpz_t x, y, A, B;
    mpz_inits(x, y, A, B, NULL);
    long e = beta_dyadic(x, a), f = beta_dyadic(y, b);
    if (e < -512 || f < -512 || out->_mpfr_prec > 256)
        unsupported("beta series range");
    long bits = out->_mpfr_prec + 32;
    if (bits < -e) bits = -e;
    if (bits < -f) bits = -f;
    if (r == MPFR_RNDF) r = MPFR_RNDN;
    mpfr_t lo;
    mpfr_init2(lo, out->_mpfr_prec);
    mpfr_flags_t saved = flags;
    int right;
    for (;;) {
        mpz_mul_2exp(A, x, bits + e);
        mpz_mul_2exp(B, y, bits + f);
        flags = 0;
        int left = beta_unit_bound(lo, A, B, bits, 0, r);
        mpfr_flags_t status = flags;
        flags = 0;
        right = beta_unit_bound(out, A, B, bits, 1, r);
        if (left && left == right && flags == status && mpfr_equal_p(lo, out)) break;
        if (bits == 2048) unsupported("beta series refinement");
        bits = bits < 1024 ? 2 * bits : 2048;
    }
    flags |= saved;
    mpfr_clear(lo);
    mpz_clears(x, y, A, B, NULL);
    record_arithmetic();
    return right;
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
    if (!mpfr_signbit(a) && !mpfr_signbit(b) && a->_mpfr_exp <= 0 && b->_mpfr_exp <= 0)
        return beta_unit(out, a, b, r);
    if (beta_sum_pole(a, b)) {
        mpfr_set_zero(out, 1);
        return 0;
    }
    unsupported("beta nonintegral pair");
}
