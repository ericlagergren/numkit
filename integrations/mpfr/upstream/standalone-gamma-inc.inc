/* Upper incomplete gamma at bounded real shapes for the private
 * standalone adapter. See README.md for the integral and enclosure proof. */

/* Bound S (x+d_0), S=2^bits. grid and offset bound S x and
 * S (1-s) in the same direction. Each step is increasing in all
 * three inputs. The lower gamma bound uses the upper denominator. */
static void gamma_inc_den(mpz_ptr den, mpz_srcptr grid, long bits,
                          mpz_srcptr offset, unsigned depth, int upper) {
    mpz_t v, unit, c;
    mpz_inits(v, unit, c, NULL);
    mpz_setbit(unit, bits);
    mpz_set(c, offset);
    mpz_addmul_ui(c, unit, depth);
    if (upper) mpz_set(den, c);
    else mpz_set_ui(den, 0);
    for (unsigned j = depth; j-- > 0;) {
        mpz_sub(c, c, unit);
        mpz_add(den, den, grid);
        mpz_set(v, den);
        mpz_addmul_ui(v, unit, j + 1);
        mpz_mul(den, den, c);
        if (upper) mpz_cdiv_q(den, den, v);
        else mpz_fdiv_q(den, den, v);
    }
    mpz_add(den, den, grid);
    mpz_clears(v, unit, c, NULL);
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
    mpz_set_ui(den, n + 1);
    mpz_mul_2exp(den, den, bits);
    gamma_inc_den(den, grid, bits, den, depth, !upper);
    mpz_mul(b, b, den);
    mpz_mul(b, b, power);
    int t = store(out, a, b, bits - e * n, 1, r);
    mpz_clears(a, b, den, NULL);
    return t;
}

/* Round q * 2^bits to an integer. q need not be positive. */
static void gamma_grid(mpz_ptr z, mpq_srcptr q, long bits, int upper) {
    mpz_mul_2exp(z, mpq_numref(q), bits);
    if (upper) mpz_cdiv_q(z, z, mpq_denref(q));
    else mpz_fdiv_q(z, z, mpq_denref(q));
}

static void gamma_exp_q(mpq_ptr q, mpq_srcptr v, long bits, uint32_t p, int upper) {
    mpz_t t;
    mpz_init(t);
    gamma_grid(t, v, bits, upper);
    int negative = mpz_sgn(t) < 0;
    mpz_abs(t, t);
    numkit_decimal *arg = dyadic(t, -bits, negative);
    gamma_inc_exp(mpq_numref(q), mpq_denref(q), arg, p, upper);
    mpq_canonicalize(q);
    numkit_decimal_free(arg);
    mpz_clear(t);
}

/* Enclose ln(x) before multiplying by a possibly negative shape. */
static void gamma_ln(mpq_ptr q, mpq_srcptr x, uint32_t p, int upper) {
    int sign = mpq_cmp_ui(x, 1, 1);
    if (!sign) {
        mpq_set_ui(q, 0, 1);
        return;
    }
    mpz_t t;
    mpz_init_set(t, mpq_numref(x));
    numkit_decimal *arg = dyadic(t, -(long)mpz_scan1(mpq_denref(x), 0), 0);
    numkit_decimal_result z = numkit_decimal_log(arg, p,
        upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR);
    if (!z.value || !normal_magnitude(q, z, sign > 0))
        unsupported("incomplete gamma logarithm");
    if (sign < 0) mpq_neg(q, q);
    numkit_decimal_free(arg);
    mpz_clear(t);
}

/* The erfc base needs only sqrt(x), and the negative half tail its
 * reciprocal. Scale by an even power of two before integer square root. */
static void gamma_power(mpq_ptr q, mpq_srcptr x, mpq_srcptr s,
                        long bits, uint32_t p, int upper) {
    if (!mpq_sgn(s) || mpq_cmp_ui(x, 1, 1) == 0) {
        mpq_set_ui(q, 1, 1);
    } else if (mpq_cmp_ui(s, 1, 1) == 0) {
        mpq_set(q, x);
    } else if (mpz_cmp_ui(mpq_denref(s), 2) == 0 && mpz_cmpabs_ui(mpq_numref(s), 1) == 0) {
        long scale = bits + (long)mpz_sizeinbase(mpq_denref(x), 2) / 2;
        mpz_t root;
        mpz_init(root);
        gamma_grid(root, x, 2 * scale, 0);
        mpz_sqrt(root, root);
        if (upper ^ (mpq_sgn(s) < 0)) mpz_add_ui(root, root, 1);
        mpq_set_z(q, root);
        mpq_div_2exp(q, q, scale);
        if (mpq_sgn(s) < 0) mpq_inv(q, q);
        mpz_clear(root);
    } else {
        gamma_ln(q, x, p, upper ^ (mpq_sgn(s) < 0));
        mpq_mul(q, q, s);
        gamma_exp_q(q, q, bits, p, upper);
    }
}

/* On [x,1] integrate the two adjacent Taylor polynomials for exp(-t).
 * Bound each moment by (1-x^(s+k))/(s+k), with -ln(x) at zero.
 * xp[0..1] encloses 2^bits x^(s+k). Even partial sums end above the
 * integral, odd ones below. Factorials determine cost, never acceptance. */
static void gamma_segment(mpq_t g[2], mpq_srcptr s, mpq_srcptr x,
                          mpq_t power[2], long bits, uint32_t p) {
    mpz_t unit, xp[2], sum[2], factor, fact, den, term;
    mpz_inits(unit, xp[0], xp[1], sum[0], sum[1], factor, fact, den, term, NULL);
    mpz_setbit(unit, bits);
    mpz_set_ui(fact, 1);
    mpz_set(factor, mpq_numref(s));
    for (int i = 0; i < 2; ++i) gamma_grid(xp[i], power[i], bits, i);
    mpq_t q;
    mpq_init(q);
    int tiny = !mpq_sgn(s) || mpz_sizeinbase(mpq_denref(s), 2) >=
               mpz_sizeinbase(factor, 2) + (size_t)bits;
    for (unsigned k = 0; ; ++k) {
        int odd = k & 1;
        int last = odd && mpz_cmp(fact, unit) > 0;
        mpz_mul(den, factor, fact);
        for (int i = 0; i < 2; ++i) {
            if (last && i) break;
            if (!k && tiny) {
                /* Avoid (1-x^s)/s near zero by bounding t^s on [x,1]. */
                gamma_ln(q, x, p, !i);
                mpq_neg(q, q);
                if (i == (mpq_sgn(s) < 0)) mpq_mul(q, q, power[i]);
                gamma_grid(term, q, bits, i);
            } else {
                int reverse = (mpz_sgn(factor) > 0) ^ odd;
                mpz_sub(term, unit, xp[i ^ reverse]);
                mpz_mul(term, term, mpq_denref(s));
                if (odd) mpz_neg(term, term);
                if (i) mpz_cdiv_q(term, term, den);
                else mpz_fdiv_q(term, term, den);
            }
            mpz_add(sum[i], sum[i], term);
        }
        if (last) break;
        mpz_add(factor, factor, mpq_denref(s));
        mpz_mul_ui(fact, fact, k + 1);
        for (int i = 0; i < 2; ++i) {
            mpz_mul(xp[i], xp[i], mpq_numref(x));
            if (i) mpz_cdiv_q(xp[i], xp[i], mpq_denref(x));
            else mpz_fdiv_q(xp[i], xp[i], mpq_denref(x));
        }
    }
    for (int i = 0; i < 2; ++i) {
        mpq_set_z(q, sum[i]);
        mpq_div_2exp(q, q, bits);
        mpq_add(g[i], g[i], q);
    }
    mpq_clear(q);
    mpz_clears(unit, xp[0], xp[1], sum[0], sum[1], factor, fact, den, term, NULL);
}

static void gamma_scale(mpz_ptr z, mpz_srcptr n, mpz_srcptr d, int upper) {
    mpz_mul(z, z, n);
    if (upper) mpz_cdiv_q(z, z, d);
    else mpz_fdiv_q(z, z, d);
}

/* g encloses Gamma(s,x), term encloses exp(-x) x^s. Align once on a
 * grid fine enough to retain the smaller exponential. Rounding after
 * each step avoids multiplying up to 256 rational denominators. */
static void gamma_shift(mpq_t g[2], mpq_t term[2], mpq_srcptr s,
                        mpq_srcptr x, long steps, long bits) {
    if (!steps) return;
    long extra = (long)mpz_sizeinbase(mpq_denref(term[0]), 2) -
                 (long)mpz_sizeinbase(mpq_numref(term[0]), 2);
    if (extra > 0) bits += extra;
    mpz_t c, value[2], t[2];
    mpz_inits(c, value[0], value[1], t[0], t[1], NULL);
    mpz_set(c, mpq_numref(s));
    mpz_srcptr d = mpq_denref(s);
    for (int i = 0; i < 2; ++i) {
        gamma_grid(value[i], g[i], bits, i);
        gamma_grid(t[i], term[i], bits, i);
    }
    for (; steps > 0; --steps) {
        for (int i = 0; i < 2; ++i) {
            gamma_scale(value[i], c, d, i);
            mpz_add(value[i], value[i], t[i]);
            gamma_scale(t[i], mpq_numref(x), mpq_denref(x), i);
        }
        mpz_add(c, c, d);
    }
    /* Descend only at x < 1 and s-1 <= -1/2. The divisor c/d is
     * negative, so (value - t) / (c/d) uses the opposite value bound. */
    for (; steps < 0; ++steps) {
        mpz_sub(c, c, d);
        mpz_swap(value[0], value[1]);
        for (int i = 0; i < 2; ++i) {
            gamma_scale(t[i], mpq_denref(x), mpq_numref(x), i);
            mpz_sub(value[i], value[i], t[i]);
            gamma_scale(value[i], d, c, i);
        }
    }
    for (int i = 0; i < 2; ++i) {
        mpq_set_z(g[i], value[i]);
        mpq_div_2exp(g[i], g[i], bits);
    }
    mpz_clears(c, value[0], value[1], t[0], t[1], NULL);
}

/* For y=max(x,1), bound Gamma(s,y) by the positive fraction. At
 * s=1/2 this encloses sqrt(pi) erfc(sqrt(y)) without rounding erfc.
 * Preserve the exponential as a rational even when it is far below
 * the caller's minimum exponent. */
static void gamma_general_bounds(mpq_t g[2], mpq_srcptr s, mpq_srcptr x,
                                 long steps, long bits, unsigned depth) {
    int small = mpq_cmp_ui(x, 1, 1) < 0;
    uint32_t p = (uint32_t)(bits * 30103 / 100000 + 10);
    mpq_t v, power[2], term[2], one;
    mpq_inits(v, power[0], power[1], term[0], term[1], one, NULL);
    mpq_set_ui(one, 1, 1);
    mpq_srcptr y = small ? one : x;
    mpz_t grid, offset, den;
    mpz_inits(grid, offset, den, NULL);
    for (int i = 0; i < 2; ++i) {
        gamma_power(power[i], x, s, bits, p, i);
        mpq_neg(v, y);
        gamma_exp_q(g[i], v, bits, p, i);
        if (!small) {
            mpq_mul(g[i], g[i], power[i]);
            mpq_set(term[i], g[i]);
        } else if (steps) {
            mpq_neg(v, x);
            gamma_exp_q(term[i], v, bits, p, i);
            mpq_mul(term[i], term[i], power[i]);
        }

        mpq_sub(v, one, s);
        gamma_grid(offset, v, bits, !i);
        gamma_grid(grid, y, bits, !i);
        gamma_inc_den(den, grid, bits, offset, depth, !i);
        mpq_set_z(v, den);
        mpq_div_2exp(v, v, bits);
        mpq_div(g[i], g[i], v);
    }
    if (small) gamma_segment(g, s, x, power, bits, p);
    gamma_shift(g, term, s, x, steps, bits);
    mpz_clears(grid, offset, den, NULL);
    mpq_clears(v, power[0], power[1], term[0], term[1], one, NULL);
}

/* Apply the size limit after removing trailing zeros. */
static void gamma_import(mpq_ptr q, mpfr_srcptr x) {
    if (mpfr_zero_p(x)) {
        mpq_set_ui(q, 0, 1);
        return;
    }
    mpz_ptr m = mpq_numref(q);
    long e = unpack(m, x);
    long zeros = (long)mpz_scan1(m, 0);
    mpz_tdiv_q_2exp(m, m, zeros);
    if (mpz_sizeinbase(m, 2) > 4096) unsupported("incomplete gamma significand");
    if (mpfr_signbit(x)) mpz_neg(m, m);
    e += zeros;
    if (e < 0) mpq_div_2exp(q, q, -e);
    else mpq_mul_2exp(q, q, e);
}

static int gamma_general(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr x, mpfr_rnd_t r) {
    if (out->_mpfr_prec > 512 || x->_mpfr_exp < -255 || x->_mpfr_exp > 12 ||
        a->_mpfr_exp > 9 || (mpfr_regular_p(a) && a->_mpfr_exp < -1023))
        unsupported("incomplete gamma range");
    mpq_t s, arg, g[2];
    mpq_inits(s, arg, g[0], g[1], NULL);
    gamma_import(s, a);
    gamma_import(arg, x);
    if (mpq_cmp_si(s, -256, 1) < 0 || mpq_cmp_ui(s, 256, 1) > 0)
        unsupported("incomplete gamma shape");

    long steps = 0;
    while (mpq_cmp_ui(s, 1, 1) > 0) {
        mpz_sub(mpq_numref(s), mpq_numref(s), mpq_denref(s));
        ++steps;
    }
    if (mpq_cmp_ui(arg, 1, 1) < 0) {
        while (mpq_cmp_si(s, -1, 2) <= 0) {
            mpz_add(mpq_numref(s), mpq_numref(s), mpq_denref(s));
            --steps;
        }
    }

    int direction = 0;
    long bits = out->_mpfr_prec + 32;
    unsigned depth = 16 + bits * bits / 32;
    for (;;) {
        gamma_general_bounds(g, s, arg, steps, bits, depth);
        if (mpq_sgn(g[0]) > 0 && mpq_cmp(g[0], g[1]) <= 0)
            direction = round_bounds(out, g[0], g[1], 0, 1, r);
        if (direction || (bits == 2048 && depth == 32768)) break;
        bits = bits >= 1024 ? 2048 : bits * 2;
        depth = depth >= 16384 ? 32768 : depth * 2;
    }
    mpq_clears(s, arg, g[0], g[1], NULL);
    if (!direction) unsupported("incomplete gamma refinement");
    record_arithmetic();
    return direction;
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
    /* For t >= 2^63, t^511 <= exp(t/4). For a <= 0 and x < 1/4
     * integrate only over [x,2x], rounding -2a toward zero. */
    if (a->_mpfr_exp <= 9 && x->_mpfr_exp >= 64)
        return extreme(out, 1, 0, away(1, r));
    if (mpfr_sgn(a) <= 0 && a->_mpfr_exp <= 9 && x->_mpfr_exp < -1) {
        __mpfr_struct twice = *a;
        if (!mpfr_zero_p(a)) ++twice._mpfr_exp;
        mpfr_flags_t saved = flags;
        long m = -mpfr_get_si(&twice, MPFR_RNDZ);
        flags = saved;
        if (-(__int128)m * (x->_mpfr_exp + 1) - 4 >= 2 * (__int128)emax)
            return mpfr_overflow(out, r, 1);
    }
    if (!mpfr_integer_p(a) || mpfr_sgn(a) > 0 || x->_mpfr_exp < -1)
        return gamma_general(out, a, x, r);
    if (a->_mpfr_exp > 9)
        unsupported("incomplete gamma shape");
    unsigned n = (unsigned)-mpfr_get_si(a, MPFR_RNDN);
    if (n > 256) unsupported("incomplete gamma shape");
    if (x->_mpfr_exp > 12 || out->_mpfr_prec > 512)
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
