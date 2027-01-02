/* These entry points reuse Decimal arithmetic through the adapter. */

int mpfr_dim(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr z, mpfr_rnd_t r) {
    if (!mpfr_lessequal_p(y, z)) return mpfr_sub(x, y, z, r);
    mpfr_set_zero(x, 1);
    return 0;
}

void mpfr_reldiff(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr z, mpfr_rnd_t r) {
    /* MPFR rounds each step at destination precision. Keep y live if
     * the caller also uses it as the destination. */
    mpfr_t diff;
    mpfr_init2(diff, x->_mpfr_prec);
    mpfr_sub(diff, y, z, r);
    mpfr_abs(diff, diff, r);
    mpfr_div(x, diff, y, r);
    mpfr_clear(diff);
}

int mpfr_roundeven(mpfr_ptr x, mpfr_srcptr y) {
    return mpfr_rint(x, y, MPFR_RNDN);
}

/* The rint_* variants first select an integer without a precision limit.
 * Only the following binary conversion contributes to the ternary value
 * and inexact flag. Decimal quantization to the units place implements
 * the first rounding independently of the destination mode. */
static int rounded_integer(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r, int how) {
    if (!mpfr_regular_p(y) || mpfr_integer_p(y)) return mpfr_set(x, y, r);
    __mpfr_struct scaled = *y;
    /* Every magnitude strictly between 0 and 1/2 gives the same integer
     * for a given sign and rounding direction. Avoid expanding 5^(-emin). */
    if (scaled._mpfr_exp < -1) scaled._mpfr_exp = -1;
    numkit_decimal *a = decimal(&scaled), *units = parse("1");
    numkit_decimal_result z = numkit_decimal_quantize(a, units, NUMKIT_MAX_PRECISION, how);
    numkit_decimal_free(units);
    numkit_decimal_free(a);
    return finish(x, z, r);
}

#define RINT_VARIANT(name, how) \
    int mpfr_rint_##name(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) { \
        return rounded_integer(x, y, r, NUMKIT_ROUNDING_##how); \
    }
RINT_VARIANT(trunc, DOWN)
RINT_VARIANT(floor, FLOOR)
RINT_VARIANT(ceil, CEILING)
RINT_VARIANT(round, HALF_UP)
RINT_VARIANT(roundeven, HALF_EVEN)
#undef RINT_VARIANT

int mpfr_frac(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    extern const mpfr_t __gmpfr_one;
    if (mpfr_inf_p(y) || mpfr_integer_p(y)) {
        mpfr_set_zero(x, y->_mpfr_sign);
        return 0;
    }
    if (!mpfr_regular_p(y) || y->_mpfr_exp <= 0) return mpfr_set(x, y, r);
    if (r != MPFR_RNDF) return mpfr_fmod(x, y, __gmpfr_one, r);
    /* Match faithful assignment by truncating before the range check.
     * Here |y| >= 1, so the fraction has at most prec(y) binary places. */
    struct environment saved = widen();
    mpfr_fmod(x, y, __gmpfr_one, MPFR_RNDZ);
    restore(saved);
    return mpfr_check_range(x, 0, r);
}

int mpfr_modf(mpfr_ptr i, mpfr_ptr f, mpfr_srcptr y, mpfr_rnd_t r) {
    /* Either output can alias the source. Write that output last. */
    int a, b;
    if (i == y) {
        b = mpfr_frac(f, y, r);
        a = mpfr_rint_trunc(i, y, r);
    } else {
        a = mpfr_rint_trunc(i, y, r);
        b = mpfr_frac(f, y, r);
    }
    return (a < 0 ? 2 : a) + 4 * (b < 0 ? 2 : b);
}

int mpfr_fmodquo(mpfr_ptr x, long *q, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    return scaled_remainder(x, q, y, w, r, 0);
}

int mpfr_remainder(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    return scaled_remainder(x, NULL, y, w, r, 1);
}

int mpfr_remquo(mpfr_ptr x, long *q, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    return scaled_remainder(x, q, y, w, r, 1);
}

/* Products of p- and q-bit operands fit exactly in p+q bits. Reuse the
 * Decimal-backed product and sum paths, with a single final rounding. */
int mpfr_dot(mpfr_ptr x, const mpfr_ptr *a, const mpfr_ptr *b,
             unsigned long count, mpfr_rnd_t r) {
    if (!count) return mpfr_sum(x, NULL, 0, r);
    if (count == 1) return mpfr_mul(x, a[0], b[0], r);
    if (count == 2) return mpfr_fmma(x, a[0], b[0], a[1], b[1], r);
    mpfr_ptr terms = calloc(count, sizeof *terms);
    mpfr_ptr *list = calloc(count, sizeof *list);
    if (!terms || !list) abort();
    struct environment saved = widen();
    emin = -EXP_LIMIT;
    emax = EXP_LIMIT;
    for (unsigned long i = 0; i < count; ++i) {
        list[i] = terms + i;
        mpfr_init2(list[i], a[i]->_mpfr_prec + b[i]->_mpfr_prec);
        if (mpfr_mul(list[i], a[i], b[i], MPFR_RNDN))
            unsupported("dot product intermediate range");
    }
    restore(saved);
    int t = mpfr_sum(x, list, count, r);
    for (unsigned long i = 0; i < count; ++i) mpfr_clear(list[i]);
    free(list);
    free(terms);
    return t;
}
