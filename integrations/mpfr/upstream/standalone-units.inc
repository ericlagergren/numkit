/* Numerics and exact-angle recognition live in numkit. For inputs
 * outside the dyadic conversion range, keep a separate binary scale
 * for a linear result, or reduce the angle modulo a whole turn. */
typedef numkit_decimal_result (*unit_op)(const numkit_decimal *, uint64_t, uint32_t, int32_t);

static int unit_angle(mpfr_ptr x, mpfr_srcptr y, unsigned long u, mpfr_rnd_t r,
                      unit_op op, int inverse, int cosine) {
    __mpfr_struct m = *y;
    long shift = 0;
    uint32_t p = work(x);
    if (mpfr_regular_p(y) && y->_mpfr_exp < MIN_DYADIC_SHIFT) {
        m._mpfr_exp = -8L * p;
        if (!cosine) shift = y->_mpfr_exp - m._mpfr_exp;
    } else if (mpfr_regular_p(y) && y->_mpfr_exp > MAX_DYADIC_SHIFT) {
        if (!inverse) {
            if (!u) { mpfr_set_nan(x); return 0; }
            mpfr_t period, reduced;
            mpfr_init2(period, 64);
            mpfr_init2(reduced, y->_mpfr_prec > 64 ? y->_mpfr_prec : 64);
            struct environment saved = widen();
            mpfr_set_ui(period, u, MPFR_RNDN);
            mpfr_fmod(reduced, y, period, MPFR_RNDN);
            restore(saved);
            int t = unit_angle(x, reduced, u, r, op, 0, cosine);
            mpfr_clears(period, reduced, (mpfr_ptr)0);
            return t;
        }
        m._mpfr_exp = 8L * p;
    }
    numkit_decimal *a = decimal(&m);
    /* Preserve tiny displacements from exact angles until the final
     * binary rounding. acos approaches a quarter turn from above for
     * small negatives, but a half turn from below near −1. atan just
     * above one approaches an eighth turn from above in magnitude. */
    int above = (cosine && inverse && m._mpfr_sign < 0 && m._mpfr_exp < 0) ||
                (op == numkit_decimal_atan_u && m._mpfr_exp == 1);
    int guard = above ? NUMKIT_ROUNDING_UP : NUMKIT_ROUNDING_DOWN;
    numkit_decimal_result z = op(a, u, p, guard);
    numkit_decimal_free(a);
    return finish_scaled(x, z, r, shift);
}

#define UNIT_ANGLE(name, inverse, cosine) \
    int mpfr_##name##u(mpfr_ptr x, mpfr_srcptr y, unsigned long u, mpfr_rnd_t r) { \
        return unit_angle(x, y, u, r, numkit_decimal_##name##_u, inverse, cosine); \
    }
UNIT_ANGLE(sin, 0, 0)
UNIT_ANGLE(cos, 0, 1)
UNIT_ANGLE(tan, 0, 0)
UNIT_ANGLE(asin, 1, 0)
UNIT_ANGLE(acos, 1, 1)
UNIT_ANGLE(atan, 1, 0)
#undef UNIT_ANGLE

int mpfr_atan2u(mpfr_ptr z, mpfr_srcptr y, mpfr_srcptr x, unsigned long u, mpfr_rnd_t r) {
    /* MPFR 4.2.1 gives a signed unit for zero scale in the left
     * half-plane, except on the axes, diagonals and infinities. */
    if (!u && mpfr_regular_p(x) && mpfr_regular_p(y) && x->_mpfr_sign < 0 &&
        mpfr_cmpabs(x, y) != 0)
        return mpfr_set_si(z, y->_mpfr_sign, r);
    __mpfr_struct a = *y, b = *x;
    long shift = 0;
    uint32_t p = work(z);
    if (mpfr_regular_p(y) && mpfr_regular_p(x)) {
        /* A common power of two leaves the argument unchanged. */
        __int128 gap = (__int128)y->_mpfr_exp - x->_mpfr_exp;
        long limit = 8L * p;
        a._mpfr_exp = gap > limit ? limit : gap < -limit ? -limit : (long)gap;
        b._mpfr_exp = 0;
        if (gap < -limit && x->_mpfr_sign > 0) shift = clamp_shift(gap + limit);
    } else {
        if (mpfr_regular_p(y)) a._mpfr_exp = 0;
        if (mpfr_regular_p(x)) b._mpfr_exp = 0;
    }
    numkit_decimal *left = decimal(&a), *right = decimal(&b);
    /* When exponents are close the diagonal
     * determines which side of the exact angle to keep. */
    int above = b._mpfr_sign < 0 && a._mpfr_exp > 0;
    if (mpfr_regular_p(&a) && mpfr_regular_p(&b) && labs(a._mpfr_exp) <= 1)
        above = (mpfr_cmpabs(&a, &b) > 0) ^ (b._mpfr_sign < 0);
    int guard = above ? NUMKIT_ROUNDING_UP : NUMKIT_ROUNDING_DOWN;
    numkit_decimal_result result = numkit_decimal_atan2_u(left, right, u, p, guard);
    numkit_decimal_free(left);
    numkit_decimal_free(right);
    return finish_scaled(z, result, r, shift);
}
