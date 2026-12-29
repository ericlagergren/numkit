/* Upper incomplete gamma at nonpositive integer shapes for the private
 * standalone adapter. See README.md for the integral and enclosure proof. */

/* For scale S = 2^bits, grid = x S exactly. Start at a strict bound on
 * d_depth and propagate d_j = (n+j+1)(x+d_{j+1})/(x+d_{j+1}+j+1).
 * This map is increasing. The lower gamma bound uses the upper d_0. */
static void gamma_inc_den(mpz_ptr den, mpz_srcptr grid, long bits,
                          unsigned n, unsigned depth, int upper) {
    mpz_t v, unit;
    mpz_inits(v, unit, NULL);
    mpz_setbit(unit, bits);
    mpz_mul_ui(den, unit, upper ? n + depth + 1 : 0);
    for (unsigned j = depth; j-- > 0;) {
        mpz_add(den, den, grid);
        mpz_set(v, den);
        mpz_addmul_ui(v, unit, j + 1);
        mpz_mul_ui(den, den, n + j + 1);
        mpz_mul_2exp(den, den, bits);
        if (upper) mpz_cdiv_q(den, den, v);
        else mpz_fdiv_q(den, den, v);
    }
    mpz_add(den, den, grid);
    mpz_clears(v, unit, NULL);
}

/* With x = m 2^e, round exp(−x) / [m^n (x+d_0) S] × 2^(bits−en).
 * numkit_decimal_exp uses Context::exp_certified. Decode that directed
 * decimal result as an exact ratio before combining the bounds. */
static int gamma_inc_bound(mpfr_ptr out, unsigned n, const numkit_decimal *neg_x,
                           mpz_srcptr power, long e, mpz_srcptr grid, long bits,
                           unsigned depth, int upper, mpfr_rnd_t r) {
    uint32_t places = (uint32_t)(bits * 30103 / 100000 + 10);
    numkit_decimal_result z = numkit_decimal_exp(neg_x, places,
        upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR);
    mpz_t a, b, den;
    mpz_inits(a, b, den, NULL);
    if (!z.value || z.flags & ~(NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) ||
        numkit_decimal_class(z.value) != NUMKIT_CLASS_POSITIVE_NORMAL ||
        ratio(a, b, z.value) || mpz_sgn(a) <= 0)
        unsupported("incomplete gamma exponential");
    numkit_decimal_free(z.value);
    gamma_inc_den(den, grid, bits, n, depth, !upper);
    mpz_mul(b, b, den);
    mpz_mul(b, b, power);
    int t = store(out, a, b, bits - e * n, 1, r);
    mpz_clears(a, b, den, NULL);
    return t;
}

int mpfr_gamma_inc(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr x, mpfr_rnd_t r) {
    if (mpfr_nan_p(a) || mpfr_nan_p(x) ||
        (mpfr_inf_p(a) && mpfr_inf_p(x) && !mpfr_signbit(a))) {
        mpfr_set_nan(out);
        return 0;
    }
    if (mpfr_inf_p(a) && !mpfr_signbit(a)) {
        mpfr_set_inf(out, 1);
        return 0;
    }
    if (mpfr_zero_p(x)) return mpfr_gamma(out, a, r);
    if (mpfr_signbit(x)) {
        mpfr_set_nan(out);
        return 0;
    }
    if (mpfr_inf_p(x)) {
        mpfr_set_zero(out, 1);
        return 0;
    }
    if (mpfr_inf_p(a)) {
        if (mpfr_cmp_ui(x, 1) < 0) mpfr_set_inf(out, 1);
        else mpfr_set_zero(out, 1);
        return 0;
    }
    if (!mpfr_integer_p(a) || mpfr_sgn(a) > 0 || a->_mpfr_exp > 9)
        unsupported("incomplete gamma shape");
    unsigned n = (unsigned)-mpfr_get_si(a, MPFR_RNDN);
    if (n > 256) unsupported("incomplete gamma shape");
    if (r == MPFR_RNDF) r = MPFR_RNDN;
    /* For x ≥ 2^63 the tail is below exp(−x) < 2^−x. At x < 1/4,
     * integrating only over [x,2x] gives Γ(−n,x) > 2^(−n−2) x^(−n). */
    if (x->_mpfr_exp >= 64) return extreme(out, 1, 0, away(1, r));
    if (x->_mpfr_exp < -1 && -(__int128)n * (x->_mpfr_exp + 1) - 2 >= emax)
        return mpfr_overflow(out, r, 1);
    if (x->_mpfr_exp < -1 || x->_mpfr_exp > 12 || out->_mpfr_prec > 512)
        unsupported("incomplete gamma range");

    /* Bound all shifts and the exact power before expanding the dyadic.
     * After this point the destination may overwrite either operand. */
    mpz_t m, power, grid;
    mpz_inits(m, power, grid, NULL);
    long e = unpack(m, x);
    long zeros = (long)mpz_scan1(m, 0);
    mpz_tdiv_q_2exp(m, m, zeros);
    e += zeros;
    if (e < -2048 || mpz_sizeinbase(m, 2) > 2048)
        unsupported("incomplete gamma significand");
    mpz_pow_ui(power, m, n);
    mpz_set(grid, m);
    numkit_decimal *neg_x = dyadic(grid, e, 1);
    mpfr_t lo;
    mpfr_init2(lo, out->_mpfr_prec);
    mpfr_flags_t saved = flags;
    int right;
    for (unsigned depth = 16; ; depth *= 2) {
        long bits = (out->_mpfr_prec + 32) << ((depth >= 512) + (depth >= 4096));
        if (bits > 2048) bits = 2048;
        if (bits < -e) bits = -e;
        mpz_mul_2exp(grid, m, e + bits);
        flags = 0;
        int left = gamma_inc_bound(lo, n, neg_x, power, e, grid, bits, depth, 0, r);
        mpfr_flags_t status = flags;
        flags = 0;
        right = gamma_inc_bound(out, n, neg_x, power, e, grid, bits, depth, 1, r);
        if (left && left == right && flags == status && mpfr_equal_p(lo, out)) break;
        if (depth == 32768) unsupported("incomplete gamma refinement");
    }
    flags |= saved;
    mpfr_clear(lo);
    numkit_decimal_free(neg_x);
    mpz_clears(m, power, grid, NULL);
    record_arithmetic();
    return right;
}
