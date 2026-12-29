/* Marsaglia polar sampling. A b-bit prefix K places a uniform coordinate
 * in [-1,1] between K/2^(b-1)-1 and (K+1)/2^(b-1)-1. Its sign is fixed
 * almost surely. Return that sign and the lower magnitude in grid units. */
static int normal_coord(mpz_ptr a, mpz_srcptr k, long bits) {
    if (mpz_tstbit(k, bits - 1)) {
        mpz_set(a, k);
        mpz_clrbit(a, bits - 1);
        return 1;
    }
    mpz_com(a, k);
    mpz_fdiv_r_2exp(a, a, bits - 1);
    return -1;
}

/* For S = U^2 + V^2 in (0,1), Z^2 = 2 U^2 (-log S)/S. The last factor
 * decreases, so use the opposite endpoint of S, represented by s grid
 * squares. The common scale of U^2 and S cancels. Floor of the integer
 * square root after floor division equals floor of the exact root. */
static int normal_bound(mpfr_ptr out, mpz_srcptr a, mpz_srcptr s, long bits,
                        int sign, int upper, mpfr_rnd_t r) {
    mpz_t n, d, u;
    mpz_inits(n, d, u, NULL);
    mpz_set(n, s);
    deviate_log_ratio(n, d, 2 * bits - 2, bits, upper);
    mpz_add_ui(u, a, upper);
    mpz_mul(u, u, u);
    mpz_mul(n, n, u);
    mpz_mul_2exp(n, n, 2 * bits + 1);
    mpz_mul(d, d, s);
    mpz_fdiv_q(n, n, d);
    mpz_sqrt(n, n);
    if (upper) mpz_add_ui(n, n, 1);
    int t = store_integer(out, n, -bits, sign, r);
    mpz_clears(n, d, u, NULL);
    return t;
}

int mpfr_nrandom(mpfr_ptr out, gmp_randstate_t state, mpfr_rnd_t r) {
    /* Squared grid denominators need 2b-2 bits of shift. */
    enum { MAX_BITS = 65536, MAX_PAIRS = 128 };
    if (out->_mpfr_prec > MAX_BITS - 16) unsupported("normal deviate precision");
    if (r == MPFR_RNDF) r = MPFR_RNDN;
    mpfr_flags_t saved = flags;
    mpfr_t lo;
    mpfr_init2(lo, out->_mpfr_prec);
    mpz_t u, v, a, b, small, large, extra;
    mpz_inits(u, v, a, b, small, large, extra, NULL);
    for (int pair = 0; pair < MAX_PAIRS; pair++) {
        long bits = out->_mpfr_prec + 16;
        mpz_urandomb(u, state, bits);
        mpz_urandomb(v, state, bits);
        for (;;) {
            int sign = normal_coord(a, u, bits);
            normal_coord(b, v, bits);
            mpz_mul(small, a, a);
            mpz_addmul(small, b, b);
            /* Reject only if the entire rectangle is outside the disk. */
            size_t scale = 2 * bits - 2;
            if (mpz_sizeinbase(small, 2) > scale) break;
            /* (a+1)^2 + (b+1)^2 = small + 2(a+b+1). */
            mpz_add(large, a, b);
            mpz_add_ui(large, large, 1);
            mpz_mul_2exp(large, large, 1);
            mpz_add(large, large, small);
            if (mpz_sgn(a) && mpz_sizeinbase(large, 2) <= scale) {
                flags = 0;
                int left = normal_bound(lo, a, large, bits, sign, 0, r);
                mpfr_flags_t status = flags;
                flags = 0;
                int right = normal_bound(out, a, small, bits, sign, 1, r);
                if (left && left == right && flags == status && mpfr_equal_p(lo, out)) {
                    flags |= saved;
                    mpz_clears(u, v, a, b, small, large, extra, NULL);
                    mpfr_clear(lo);
                    record_arithmetic();
                    return right;
                }
            }
            /* Refine both coordinates in place even at a disk boundary. */
            if (bits == MAX_BITS) unsupported("normal deviate refinement");
            long more = bits < MAX_BITS - bits ? bits : MAX_BITS - bits;
            extend_prefix(u, state, extra, more);
            extend_prefix(v, state, extra, more);
            bits += more;
        }
    }
    unsupported("normal deviate rejection limit");
}

/* The legacy interface packs each nonzero direction as 1 (above) or
 * 2 (below). Draw only the requested components, in destination order.
 * mpfr_nrandom preserves sticky flags across the second draw. */
int mpfr_grandom(mpfr_ptr first, mpfr_ptr second, gmp_randstate_t state, mpfr_rnd_t r) {
    int a = mpfr_nrandom(first, state, r);
    int b = second ? mpfr_nrandom(second, state, r) : 0;
    return (a < 0 ? 2 : a) + 4 * (b < 0 ? 2 : b);
}
