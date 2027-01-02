/* Compile with the same configure flags as the MPFR test objects, which
 * expand mpfr_const_* into calls to mpfr_cache with private TLS objects.
 * The adapter computes each constant on demand and retains no allocations. */
#include "mpfr-impl.h"

#if !defined(MPFR_USE_THREAD_SAFE) || defined(MPFR_WANT_SHARED_CACHE) || defined(MPFR_USE_LOGGING)
#error "Standalone tests require MPFR's default thread-local caches"
#endif

MPFR_CACHE_ATTR mpfr_cache_t __gmpfr_cache_const_pi = {{.func = mpfr_const_pi}};
MPFR_CACHE_ATTR mpfr_cache_t __gmpfr_cache_const_log2 = {{.func = mpfr_const_log2}};
MPFR_CACHE_ATTR mpfr_cache_t __gmpfr_cache_const_euler = {{.func = mpfr_const_euler}};
MPFR_CACHE_ATTR mpfr_cache_t __gmpfr_cache_const_catalan = {{.func = mpfr_const_catalan}};

int mpfr_cache(mpfr_ptr x, mpfr_cache_t cache, mpfr_rnd_t rnd) {
    return cache->func(x, rnd);
}

void mpfr_clear_cache(mpfr_cache_t cache) { (void)cache; }

/* Tests also inspect the private allocation prefix and use arbitrary-size
 * exponents for operands of addition and subtraction. */
int mpfr_check(mpfr_srcptr x) {
    if (!x || !MPFR_MANT(x) || (MPFR_SIGN(x) != 1 && MPFR_SIGN(x) != -1) ||
        MPFR_PREC(x) < MPFR_PREC_MIN || MPFR_PREC(x) > MPFR_PREC_MAX ||
        MPFR_GET_ALLOC_SIZE(x) < MPFR_LIMB_SIZE(x)) return 0;
    if (MPFR_IS_NAN(x) || MPFR_IS_ZERO(x) || MPFR_IS_INF(x)) return 1;
    if (MPFR_EXP(x) < MPFR_EMIN_MIN || MPFR_EXP(x) > MPFR_EMAX_MAX) return 0;
    unsigned padding = (GMP_NUMB_BITS - MPFR_PREC(x) % GMP_NUMB_BITS) % GMP_NUMB_BITS;
    return (MPFR_MANT(x)[MPFR_LIMB_SIZE(x)-1] >> (GMP_NUMB_BITS-1)) &&
           !(MPFR_MANT(x)[0] & (((mp_limb_t)1 << padding) - 1));
}

mpfr_exp_t mpfr_ubf_zexp2exp(mpz_ptr z) {
    if (mpz_fits_slong_p(z)) return mpz_get_si(z);
    return mpz_sgn(z) < 0 ? LONG_MIN : LONG_MAX;
}

mpfr_exp_t mpfr_ubf_diff_exp(mpfr_srcptr x, mpfr_srcptr y) {
    mpz_t a, b;
    mpz_inits(a, b, NULL);
    if (MPFR_IS_UBF(x)) mpz_set(a, MPFR_ZEXP(x));
    else mpz_set_si(a, MPFR_EXP(x));
    if (MPFR_IS_UBF(y)) mpz_set(b, MPFR_ZEXP(y));
    else mpz_set_si(b, MPFR_EXP(y));
    mpz_sub(a, a, b);
    mpfr_exp_t e = mpfr_ubf_zexp2exp(a);
    mpz_clears(a, b, NULL);
    return e;
}
