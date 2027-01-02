/* The legacy root entry point preserves the sign of zero at even degrees. */
int mpfr_root(mpfr_ptr x, mpfr_srcptr y, unsigned long n, mpfr_rnd_t r) {
    if (n && mpfr_zero_p(y)) return mpfr_set(x, y, r);
    return mpfr_rootn_ui(x, y, n, r);
}

int mpfr_pow_sj(mpfr_ptr x, mpfr_srcptr y, intmax_t n, mpfr_rnd_t r) {
    _Static_assert(INTMAX_MAX == LONG_MAX, "intmax_t must fit long");
    return mpfr_pow_si(x, y, n, r);
}

/* IEEE powr excludes negative bases and indeterminate powers, and
 * treats both signed zeros as +0. Other cases use the same Rust power. */
int mpfr_powr(mpfr_ptr x, mpfr_srcptr y, mpfr_srcptr w, mpfr_rnd_t r) {
    if (mpfr_nan_p(y) || mpfr_nan_p(w) || (mpfr_signbit(y) && !mpfr_zero_p(y)) ||
        (mpfr_zero_p(w) && (mpfr_zero_p(y) || mpfr_inf_p(y))) ||
        (mpfr_inf_p(w) && mpfr_cmp_ui(y, 1) == 0)) {
        mpfr_set_nan(x);
        return 0;
    }
    __mpfr_struct magnitude = *y;
    magnitude._mpfr_sign = 1;
    return mpfr_pow(x, &magnitude, w, r);
}

int mpfr_rootn_si(mpfr_ptr x, mpfr_srcptr y, long n, mpfr_rnd_t r) {
    if (n >= 0) return mpfr_rootn_ui(x, y, n, r);
    if (mpfr_zero_p(y)) {
        flags |= MPFR_FLAGS_DIVBY0;
        mpfr_set_inf(x, n % 2 ? y->_mpfr_sign : 1);
        return 0;
    }
    if (n == -1) return mpfr_ui_div(x, 1, y, r);
    if (mpfr_nan_p(y) || (mpfr_signbit(y) && n % 2 == 0)) {
        mpfr_set_nan(x);
        return 0;
    }
    if (mpfr_inf_p(y)) {
        mpfr_set_zero(x, y->_mpfr_sign);
        return 0;
    }
    return root_magnitude(x, y, -(unsigned long)n, 1, r);
}

int mpfr_rec_sqrt(mpfr_ptr x, mpfr_srcptr y, mpfr_rnd_t r) {
    return mpfr_rootn_si(x, y, -2, r);
}

int mpfr_compound_si(mpfr_ptr x, mpfr_srcptr y, long n, mpfr_rnd_t r) {
    if (mpfr_regular_p(y)) {
        /* Even after multiplication by a signed 64-bit count the
         * correction is below half a destination ulp at one. */
        if (y->_mpfr_exp < -x->_mpfr_prec - 70) {
            if (!n) return mpfr_set_ui(x, 1, r);
            return near_one(x, (n < 0 ? -1 : 1) * y->_mpfr_sign, r);
        }
        if (y->_mpfr_exp > MAX_DYADIC_SHIFT) {
            if (mpfr_signbit(y)) {
                mpfr_set_nan(x);
                return 0;
            }
            if (!n) return mpfr_set_ui(x, 1, r);
            if (n == 1) return mpfr_add_ui(x, y, 1, r);
            /* 1+y > 2^(e−1). Only use that bound when the entire
             * interval overflows or lies below half the minimum. */
            __int128 bound = (__int128)(y->_mpfr_exp - 1) * n;
            if (n > 0 && bound >= emax) return mpfr_overflow(x, r, 1);
            if (n < 0 && bound <= emin - 2) return extreme(x, 1, 0, away(1, r));
            unsupported("compound outside Decimal conversion range");
        }
    }
    /* For −1 < y ≤ −1/2, cancellation can make 1+y a small
     * binary power. Its nth power may need arbitrarily many decimal
     * digits even when the binary result has only a single bit. */
    int cancellation = mpfr_signbit(y) && y->_mpfr_exp == 0;
    if (n >= INT32_MIN && n <= INT32_MAX && !cancellation) {
        numkit_decimal *a = decimal(y);
        uint32_t p = unary_work(x, y);
        if (p < 2 * x->_mpfr_prec + 32) p = 2 * x->_mpfr_prec + 32;
        /* The unit in 1+y can decide the side of a binary rounding
         * boundary even when y is itself an exact power of two. */
        if (mpfr_regular_p(y)) p += (labs(y->_mpfr_exp) * 30103 + 99999) / 100000;
        numkit_decimal_result z = numkit_decimal_compound(a, n, p, mode(r));
        numkit_decimal_free(a);
        return finish(x, z, r);
    }
    /* Preserve every bit of 1+y for the scaled power path. It also
     * accepts period counts outside the 32-bit Decimal API. */
    if (mpfr_nan_p(y) || mpfr_cmp_si(y, -1) < 0) {
        mpfr_set_nan(x);
        return 0;
    }
    long gap = mpfr_regular_p(y) ? labs(y->_mpfr_exp) : 0;
    mpfr_t base;
    mpfr_init2(base, y->_mpfr_prec + gap + 2);
    EXACT_OPERAND(mpfr_add_ui(base, y, 1, MPFR_RNDN));
    int t = mpfr_pow_si(x, base, n, r);
    mpfr_clear(base);
    return t;
}
