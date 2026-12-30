/* Real inversion for |y| = u 2^(e-1) with 1 <= u < 2. All three
 * Decimal quantities are positive, except the exact ln(1) = 0. */
static int li2_endpoint(mpq_ptr q, const numkit_decimal *u, long e, int negative,
                        int upper, uint32_t p) {
    int m = upper ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR;
    int reversed = upper ? NUMKIT_ROUNDING_FLOOR : NUMKIT_ROUNDING_CEILING;
    numkit_decimal *one = parse("1"), *two = parse("2");
    mpq_t a, b, z;
    mpq_inits(a, b, z, NULL);
    int ok = (!u || normal_magnitude(a, numkit_decimal_log(u, p, m), 1)) &&
        normal_magnitude(b, numkit_decimal_log(two, p, m), 1) &&
        normal_magnitude(z, numkit_decimal_dilog(one, p, negative ? m : reversed), 1);
    if (ok) {
        /* |Re Li₂(y)| = ln²|y|/2 + c ζ(2) + Li₂(1/y), with
         * c = +1 for y < 0 and -2 for y > 0. */
        mpq_set_si(q, e - 1, 1);
        mpq_mul(q, q, b);
        mpq_add(q, q, a);
        mpq_mul(q, q, q);
        mpq_div_2exp(q, q, 1);
        if (!negative) {
            mpq_mul_2exp(z, z, 1);
            mpq_neg(z, z);
        }
        mpq_add(q, q, z);
        /* 0 < |Li₂(1/y)| < 2^(2-e) <= 2^(-4p), with the sign of y. */
        if (upper != negative) {
            mpq_set_si(a, negative ? -1 : 1, 1);
            mpq_div_2exp(a, a, 4L * p);
            mpq_add(q, q, a);
        }
    }
    mpq_clears(a, b, z, NULL);
    numkit_decimal_free(two);
    numkit_decimal_free(one);
    return ok;
}

static int large_li2(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    enum { limit = 128 };
    _Static_assert(MAX_DYADIC_SHIFT - 1 >= 4 * limit, "reciprocal tail");
    __mpfr_struct normalized = *y;
    normalized._mpfr_exp = 1;
    normalized._mpfr_sign = 1;
    numkit_decimal *u = mpfr_min_prec(y) == 1 ? NULL : decimal(&normalized);
    int negative = mpfr_signbit(y) != 0;
    long e = y->_mpfr_exp;
    mpq_t lo, hi;
    mpq_inits(lo, hi, NULL);
    uint32_t p = work(x);
    if (p > limit) p = limit;
    int direction = 0;
    for (;;) {
        if (li2_endpoint(lo, u, e, negative, 0, p) &&
            li2_endpoint(hi, u, e, negative, 1, p) &&
            mpq_sgn(lo) > 0 && mpq_cmp(lo, hi) < 0)
            direction = round_bounds(x, lo, hi, 0, -1, r);
        if (direction || p == limit) break;
        p = p > limit / 2 ? limit : 2 * p;
    }
    mpq_clears(lo, hi, NULL);
    if (u) numkit_decimal_free(u);
    if (!direction) unsupported("large dilogarithm rounding");
    record_arithmetic();
    return direction;
}
