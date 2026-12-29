/* Upper incomplete gamma at selected integer shapes for the private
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

static void gamma_inc_exp(mpz_ptr a, mpz_ptr b, const numkit_decimal *arg,
                          uint32_t places, int upper) {
    numkit_decimal_result z = numkit_decimal_exp(arg, places,
        upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR);
    if (!z.value || z.flags & ~(NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) ||
        numkit_decimal_class(z.value) != NUMKIT_CLASS_POSITIVE_NORMAL ||
        ratio(a, b, z.value) || mpz_sgn(a) <= 0)
        unsupported("incomplete gamma exponential");
    numkit_decimal_free(z.value);
}

/* For 1024 <= n < 2^32 and 0 < x <= 1, enclose the log of the complete
 * gamma ratio relative to 1023!, then account for the missing integral.
 * The fixed grid bounds work independently of the exponent of x. */
enum { GAMMA_GRID = 192 };

static void gamma_log_grid(mpz_ptr out, unsigned long n, int upper) {
    mpz_t d;
    mpz_init(d);
    mpz_set_ui(out, n);
    numkit_decimal *arg = integer(out);
    numkit_decimal_result z = numkit_decimal_log(arg, 64,
        upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR);
    numkit_decimal_free(arg);
    if (!z.value || z.flags & ~(NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) ||
        numkit_decimal_class(z.value) != NUMKIT_CLASS_POSITIVE_NORMAL ||
        ratio(out, d, z.value) || mpz_sgn(out) <= 0)
        unsupported("incomplete gamma logarithm");
    numkit_decimal_free(z.value);
    mpz_mul_2exp(out, out, GAMMA_GRID);
    if (upper) mpz_cdiv_q(out, out, d);
    else mpz_fdiv_q(out, out, d);
    mpz_clear(d);
}

/* For positive n, the Stirling correction lies between the sums through
 * n^-7 and n^-9 (DLMF 5.11). Round subtracted terms oppositely. */
static void gamma_correction(mpz_ptr out, unsigned long n, int upper) {
    static const unsigned den[] = {12, 360, 1260, 1680, 1188};
    mpz_t unit, t;
    mpz_inits(unit, t, NULL);
    mpz_setbit(unit, GAMMA_GRID);
    mpz_set_ui(out, 0);
    for (int i = 0; i < 4 + upper; ++i) {
        mpz_ui_pow_ui(t, n, 2 * i + 1);
        mpz_mul_ui(t, t, den[i]);
        if (upper != (i & 1)) mpz_cdiv_q(t, unit, t);
        else mpz_fdiv_q(t, unit, t);
        if (i & 1) mpz_sub(out, out, t);
        else mpz_add(out, out, t);
    }
    mpz_clears(unit, t, NULL);
}

static int gamma_large_bound(mpfr_ptr out, unsigned long n, int upper, mpfr_rnd_t r) {
    mpz_t v, ln2, t, a, b;
    mpz_inits(v, ln2, t, a, b, NULL);
    gamma_log_grid(v, n, upper);
    gamma_log_grid(ln2, 2, !upper);
    mpz_mul_ui(v, v, 2 * n - 1);
    if (upper) mpz_cdiv_q_2exp(v, v, 1);
    else mpz_fdiv_q_2exp(v, v, 1);
    mpz_submul_ui(v, ln2, (2 * 1024 - 1) * 5);
    mpz_set_ui(t, n - 1024);
    mpz_mul_2exp(t, t, GAMMA_GRID);
    mpz_sub(v, v, t);
    gamma_correction(t, n, upper);
    mpz_add(v, v, t);
    gamma_correction(t, 1024, !upper);
    mpz_sub(v, v, t);

    /* v bounds log(Gamma(n)/1023!) in grid units. Choose a nonnegative
     * binary shift independently on each side. Subtracting shift times
     * the opposite bound on log 2 keeps the remainder directed. */
    long shift = 0;
    if (mpz_sgn(v) > 0) {
        mpz_fdiv_q(t, v, ln2);
        if (!mpz_fits_slong_p(t)) unsupported("incomplete gamma scale");
        shift = mpz_get_si(t);
        mpz_submul_ui(v, ln2, shift);
    }
    int negative = mpz_sgn(v) < 0;
    mpz_abs(v, v);
    numkit_decimal *remainder = dyadic(v, -GAMMA_GRID, negative);
    gamma_inc_exp(a, b, remainder, 64, upper);
    numkit_decimal_free(remainder);
    mpz_fac_ui(t, 1023);
    mpz_mul(a, a, t);
    if (!upper) {
        /* Integral from 0 to x < 1/n, and Gamma(n) >= 2^(n-2).
         * Multiply the lower bound exactly by 1 - 2^-GAMMA_GRID. */
        mpz_mul_2exp(t, a, GAMMA_GRID);
        mpz_sub(a, t, a);
        mpz_mul_2exp(b, b, GAMMA_GRID);
    }
    int ternary = store(out, a, b, shift, 1, r);
    mpz_clears(v, ln2, t, a, b, NULL);
    return ternary;
}

/* With x = m 2^e, round exp(−x) / [m^n (x+d_0) S] × 2^(bits−en).
 * numkit_decimal_exp uses Context::exp_certified. Decode that directed
 * decimal result as an exact ratio before combining the bounds. */
static int gamma_inc_bound(mpfr_ptr out, unsigned n, const numkit_decimal *neg_x,
                           mpz_srcptr power, long e, mpz_srcptr grid, long bits,
                           unsigned depth, int upper, mpfr_rnd_t r) {
    uint32_t places = (uint32_t)(bits * 30103 / 100000 + 10);
    mpz_t a, b, den;
    mpz_inits(a, b, den, NULL);
    gamma_inc_exp(a, b, neg_x, places, upper);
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
    if (r == MPFR_RNDF) r = MPFR_RNDN;
    if (mpfr_sgn(a) > 0 && a->_mpfr_exp >= 11 && a->_mpfr_exp <= 32 &&
        mpfr_integer_p(a) && mpfr_cmp_ui(x, 1) <= 0 && out->_mpfr_prec <= 64) {
        unsigned long n = mpfr_get_ui(a, MPFR_RNDN);
        mpfr_t lo;
        mpfr_init2(lo, out->_mpfr_prec);
        mpfr_flags_t saved = flags;
        flags = 0;
        int left = gamma_large_bound(lo, n, 0, r);
        mpfr_flags_t status = flags;
        flags = 0;
        int right = gamma_large_bound(out, n, 1, r);
        if (!left || left != right || flags != status || !mpfr_equal_p(lo, out))
            unsupported("incomplete gamma large shape rounding");
        flags |= saved;
        mpfr_clear(lo);
        record_arithmetic();
        return right;
    }
    if (!mpfr_integer_p(a) || mpfr_sgn(a) > 0 || a->_mpfr_exp > 9)
        unsupported("incomplete gamma shape");
    unsigned n = (unsigned)-mpfr_get_si(a, MPFR_RNDN);
    if (n > 256) unsupported("incomplete gamma shape");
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
