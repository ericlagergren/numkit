/* Sample an exponential deviate by revealing a uniform variate one
 * prefix at a time. The stream is specific to this private adapter. */

/* -log is decreasing, and ratio() decodes a magnitude. Evaluate log
 * upward at the right endpoint for a lower bound and vice versa. */
static void deviate_log_ratio(mpz_ptr n, mpz_ptr d, long scale, long bits, int upper) {
    numkit_decimal *x = dyadic(n, -scale, 0);
    uint32_t places = (uint32_t)(bits * 30103 / 100000 + 10);
    numkit_decimal_result z = numkit_decimal_log(x, places,
        upper ? NUMKIT_ROUNDING_FLOOR : NUMKIT_ROUNDING_CEILING);
    numkit_decimal_free(x);
    if (!z.value || z.flags & ~(NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED) ||
        numkit_decimal_class(z.value) != NUMKIT_CLASS_NEGATIVE_NORMAL ||
        ratio(n, d, z.value) || mpz_sgn(n) <= 0)
        unsupported("random deviate logarithm");
    numkit_decimal_free(z.value);
}

static void extend_prefix(mpz_ptr prefix, gmp_randstate_t state, mpz_ptr extra, long more) {
    mpz_urandomb(extra, state, more);
    mpz_mul_2exp(prefix, prefix, more);
    mpz_add(prefix, prefix, extra);
}

static int erandom_bound(mpfr_ptr out, mpz_srcptr prefix, long bits,
                         int upper, mpfr_rnd_t r) {
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    mpz_add_ui(n, prefix, !upper);
    deviate_log_ratio(n, d, bits, bits, upper);
    int t = store(out, n, d, 0, 1, r);
    mpz_clears(n, d, NULL);
    return t;
}

int mpfr_erandom(mpfr_ptr out, gmp_randstate_t state, mpfr_rnd_t r) {
    enum { MAX_BITS = 65536 };
    if (out->_mpfr_prec > MAX_BITS - 16) unsupported("exponential deviate precision");
    if (r == MPFR_RNDF) r = MPFR_RNDN;
    mpfr_flags_t saved = flags;
    mpfr_t lo;
    mpfr_init2(lo, out->_mpfr_prec);
    mpz_t prefix, extra;
    mpz_inits(prefix, extra, NULL);
    long bits = out->_mpfr_prec + 16;
    mpz_urandomb(prefix, state, bits);
    int right;
    for (;;) {
        /* A prefix K means the uniform lies between K/2^bits and
         * (K+1)/2^bits. Extend either edge cell before taking a log. */
        if (mpz_sgn(prefix) && mpz_popcount(prefix) != (mp_bitcnt_t)bits) {
            flags = 0;
            int left = erandom_bound(lo, prefix, bits, 0, r);
            mpfr_flags_t status = flags;
            flags = 0;
            right = erandom_bound(out, prefix, bits, 1, r);
            if (left && left == right && flags == status && mpfr_equal_p(lo, out)) break;
        }
        /* Resampling an ambiguous prefix would bias the distribution. */
        if (bits == MAX_BITS) unsupported("exponential deviate refinement");
        long more = bits < MAX_BITS - bits ? bits : MAX_BITS - bits;
        extend_prefix(prefix, state, extra, more);
        bits += more;
    }
    flags |= saved;
    mpz_clears(prefix, extra, NULL);
    mpfr_clear(lo);
    record_arithmetic();
    return right;
}
