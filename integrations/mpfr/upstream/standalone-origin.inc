static int normal_magnitude(mpq_ptr q, numkit_decimal_result z, int positive) {
    int ok = z.flags == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) &&
        numkit_decimal_class(z.value) == (positive ? NUMKIT_CLASS_POSITIVE_NORMAL
                                                   : NUMKIT_CLASS_NEGATIVE_NORMAL) &&
        !ratio(mpq_numref(q), mpq_denref(q), z.value);
    numkit_decimal_free(z.value);
    if (ok) mpq_canonicalize(q);
    return ok;
}

/* Ai is positive at zero. The other kernels are negative at the small
 * positive surrogate, so their magnitude bounds reverse the direction. */
enum origin_function { ORIGIN_EI, ORIGIN_Y0, ORIGIN_Y1, ORIGIN_AI };

static int origin_value(mpq_ptr q, const numkit_decimal *t, uint32_t p,
                        enum origin_function op, int upper) {
    int positive = op == ORIGIN_AI;
    int m = upper == positive ? NUMKIT_ROUNDING_CEILING : NUMKIT_ROUNDING_FLOOR;
    numkit_decimal_result z = positive ? numkit_decimal_airy_ai(t, p, m)
        : op == ORIGIN_EI ? numkit_decimal_ei(t, p, m)
        : numkit_decimal_bessel_y(t, op == ORIGIN_Y1, p, m);
    return normal_magnitude(q, z, positive);
}

static int origin_pair(mpq_ptr lo, mpq_ptr hi, mpfr_srcptr t, uint32_t p,
                       enum origin_function op) {
    numkit_decimal *a = op == ORIGIN_AI ? parse("0") : decimal(t);
    int ok = origin_value(lo, a, p, op, 0) && origin_value(hi, a, p, op, 1) &&
        mpq_cmp(lo, hi) <= 0;
    numkit_decimal_free(a);
    return ok;
}

/* |y| = t 2^-d, 2^(-D-1) <= t < 2^-D. For Ei and Y0 the logarithmic
 * part extrapolates exactly from t and t/2. For Y1 keep the binary
 * factor 2^d outside both rational endpoints. See standalone-origin.md. */
static int origin_bounds(mpq_ptr lo, mpq_ptr hi, mpfr_srcptr y, uint32_t p,
                         enum origin_function op, long *shift) {
    long D = 4L * p;
    long d = -y->_mpfr_exp - D;
    __mpfr_struct t = *y;
    t._mpfr_exp = -D;
    t._mpfr_sign = 1;
    if (!origin_pair(lo, hi, &t, p, op)) return 0;
    mpq_t err;
    mpq_init(err);
    if (op == ORIGIN_AI) {
        /* Both Taylor progressions have ratio <= |y|^3. Their total
         * displacement from Ai(0) is below 4|y| < 4 * 2^-D. */
        *shift = 0;
        mpq_set_ui(err, 1, 1);
        mpq_div_2exp(err, err, D - 2);
    } else if (op == ORIGIN_Y1) {
        *shift = d;
        mpq_set_ui(err, 8, 1);
    } else {
        *shift = 0;
        t._mpfr_exp--;
        mpq_t a, b, factor;
        mpq_inits(a, b, factor, NULL);
        int ok = origin_pair(a, b, &t, p, op);
        if (ok) {
            /* A+d(B-A) has a negative coefficient on A for d > 1. */
            mpq_set_si(factor, d, 1);
            mpq_sub(a, a, hi);
            mpq_sub(b, b, lo);
            mpq_mul(a, a, factor);
            mpq_mul(b, b, factor);
            mpq_add(a, a, hi);
            mpq_add(hi, b, lo);
            mpq_set(lo, a);
            mpq_div_2exp(err, factor, D - 3);
        }
        mpq_clears(a, b, factor, NULL);
        if (!ok) { mpq_clear(err); return 0; }
    }
    mpq_sub(lo, lo, err);
    mpq_add(hi, hi, err);
    mpq_clear(err);
    return mpq_sgn(lo) > 0 && mpq_cmp(lo, hi) < 0;
}

/* Check both endpoint roundings before writing a possibly aliased x.
 * Test newly raised flags separately from the caller's sticky flags.
 * Both rational arguments are consumed as scratch space by store. */
static int round_bounds(mpfr_ptr x, mpq_ptr lo, mpq_ptr hi, long shift,
                        int sign, mpfr_rnd_t r) {
    mpfr_flags_t saved = flags;
    mpfr_t a, b;
    mpfr_inits2(x->_mpfr_prec, a, b, (mpfr_ptr)0);
    flags = 0;
    int first = store(a, mpq_numref(lo), mpq_denref(lo), shift, sign, r);
    mpfr_flags_t raised = flags;
    flags = 0;
    int last = store(b, mpq_numref(hi), mpq_denref(hi), shift, sign, r);
    int agree = first && first == last && raised == flags && mpfr_equal_p(a, b);
    if (agree) mpfr_set(x, a, MPFR_RNDN);
    flags = agree ? saved | raised : saved;
    mpfr_clears(a, b, (mpfr_ptr)0);
    return agree ? first : 0;
}

static int origin_limit(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r,
                        enum origin_function op, int sign) {
    if (y->_mpfr_exp < -EXP_LIMIT || y->_mpfr_exp >= MIN_DYADIC_SHIFT)
        unsupported("tiny argument exponent");
    mpq_t lo, hi;
    mpq_inits(lo, hi, NULL);
    uint32_t limit = op == ORIGIN_AI ? 512 : 256;
    uint32_t p = work(x);
    if (p > limit) p = limit;
    int direction = 0;
    for (;;) {
        /* The surrogate and its half must both transfer exactly. */
        if (op != ORIGIN_AI && mpfr_min_prec(y) > -MIN_DYADIC_SHIFT - 4L * p - 1) break;
        long shift;
        if (origin_bounds(lo, hi, y, p, op, &shift)) {
            direction = round_bounds(x, lo, hi, shift, sign, r);
            if (direction) break;
        }
        if (p == limit) break;
        p = p > limit / 2 ? limit : 2 * p;
    }
    mpq_clears(lo, hi, NULL);
    if (!direction) unsupported("tiny argument rounding");
    record_arithmetic();
    return direction;
}
