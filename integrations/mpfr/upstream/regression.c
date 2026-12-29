/* Exercise the same cases against stock MPFR and the private adapter. */
#ifdef NUMKIT_MPFR_STANDALONE
#define _MPFR_NO_DEPRECATED_GRANDOM
#endif
#include <assert.h>
#include <stdio.h>
#include <mpfr.h>

static void exponent_limits(mpfr_ptr a, mpfr_ptr b, mpfr_ptr v) {
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    mpq_t q;
    mpq_init(q);
    mpq_set_ui(q, 2, 1);
    assert(mpfr_set_emax(1) == 0);
    mpfr_set_d(a, 0.5, MPFR_RNDN);
    mpfr_clear_flags();
    /* Call the function even if the header recognizes powers of two. */
    assert((mpfr_div_ui)(v, a, 2, MPFR_RNDN) == 0 && mpfr_cmp_d(v, 0.25) == 0);
    assert(mpfr_div_q(v, a, q, MPFR_RNDN) == 0 && mpfr_cmp_d(v, 0.25) == 0);
    assert(mpfr_d_sub(v, 2.0, a, MPFR_RNDN) == 0 && mpfr_cmp_d(v, 1.5) == 0);
    mpfr_set_inf(b, 1);
    assert(mpfr_cmp_ui(b, 2) > 0 && mpfr_cmp_d(b, 2.0) > 0);
    assert(mpfr_cmp_ui_2exp(b, 1, 3000000000L) > 0);
    assert(!mpfr_overflow_p() && !mpfr_inexflag_p());
    assert(mpfr_sqrt_ui(v, 2, MPFR_RNDN) != 0);
    assert(mpfr_cmp_d(v, 1.4142135623730951) == 0);
    assert(mpfr_get_emax() == 1);
    assert(mpfr_add_ui(v, a, 2, MPFR_RNDN) > 0 && mpfr_inf_p(v));
    assert(mpfr_overflow_p());
    assert(mpfr_set_emin(0) == 0);
    mpfr_clear_flags();
    assert(mpfr_add_d(v, a, 0.25, MPFR_RNDN) == 0 && mpfr_cmp_d(v, 0.75) == 0);
    mpfr_set_zero(b, 1);
    assert(mpfr_cmp_ui_2exp(b, 1, -3000000000L) < 0);
    /* Distinct rounded endpoints must not compare equal as infinities. */
    mpfr_set_d(a, 1.9375, MPFR_RNDN);
    assert(!mpfr_can_round(a, 2, MPFR_RNDD, MPFR_RNDN, 3));
    assert(!mpfr_underflow_p() && !mpfr_overflow_p() && !mpfr_inexflag_p());
    mpq_clear(q);
    assert(mpfr_set_emin(low) == 0);
    assert(mpfr_set_emax(high) == 0);

    /* Rounding the significand is independent of the exponent, even
     * when both interval endpoints would underflow or overflow. */
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    assert(mpfr_set_emax(mpfr_get_emax_max()) == 0);
    for (int sign = -1; sign <= 1; sign += 2) {
        assert(mpfr_set_exp(a, sign < 0 ? mpfr_get_emin() : mpfr_get_emax()) == 0);
        assert(!mpfr_can_round(a, 2, MPFR_RNDD, MPFR_RNDN, 3));
        assert(mpfr_can_round(a, 8, MPFR_RNDD, MPFR_RNDN, 3));
        assert(mpfr_flags_save() == 0);
    }
    assert(mpfr_set_emin(low) == 0);
    assert(mpfr_set_emax(high) == 0);

    /* AGM is homogeneous. Squaring either magnitude exceeds the
     * exponent range, but the final mean fits at both scales. */
    for (int sign = -1; sign <= 1; sign += 2) {
        long k = sign * 600000000L;
        mpfr_set_ui_2exp(a, 64, k, MPFR_RNDN);
        mpfr_set_ui_2exp(b, 32, k, MPFR_RNDN);
        mpfr_clear_flags();
        mpfr_agm(v, a, b, MPFR_RNDN);
        assert(!mpfr_underflow_p() && !mpfr_overflow_p());
        assert(mpfr_div_2si(v, v, k, MPFR_RNDN) == 0);
        assert(mpfr_cmp_d(v, 46.61731299350102) == 0);
    }
    assert(mpfr_get_emin() == low && mpfr_get_emax() == high);
}

/* Exercise logarithmic poles in place, including tlog's 21-bit RNDD case. */
static void check_logs(void) {
    int (*const logs[])(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t) = {
        mpfr_log, mpfr_log2, mpfr_log10
    };
    mpfr_t x;
    mpfr_init2(x, 21);
    mpfr_set_ui(x, 1000, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_log10(x, x, MPFR_RNDN) == 0 && mpfr_cmp_ui(x, 3) == 0);
    assert(mpfr_flags_save() == 0);

    /* ln(2^-2048) exceeds the restricted exponent range, but its
     * base-ten logarithm is between -617 and -616. */
    mpfr_exp_t high = mpfr_get_emax();
    mpfr_set_ui_2exp(x, 1, -2048, MPFR_RNDN);
    assert(mpfr_set_emax(10) == 0);
    assert(mpfr_log10(x, x, MPFR_RNDD) < 0);
    assert(mpfr_cmp_si(x, -617) > 0 && mpfr_cmp_si(x, -616) < 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_set_emax(high) == 0);

    for (int sign = -1; sign <= 1; sign += 2) {
        for (size_t i = 0; i < sizeof logs / sizeof logs[0]; ++i) {
            mpfr_set_zero(x, sign);
            mpfr_clear_flags();
            mpfr_set_erangeflag();
            assert(logs[i](x, x, MPFR_RNDD) == 0);
            assert(mpfr_inf_p(x) && mpfr_signbit(x));
            assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_DIVBY0));
        }
        mpfr_set_zero(x, sign);
        mpfr_clear_flags();
        assert(mpfr_log1p(x, x, MPFR_RNDD) == 0);
        assert(mpfr_zero_p(x) && !!mpfr_signbit(x) == (sign < 0));
        assert(mpfr_flags_save() == 0);
    }
    mpfr_set_si(x, -1, MPFR_RNDN);
    assert(mpfr_log1p(x, x, MPFR_RNDN) == 0);
    assert(mpfr_inf_p(x) && mpfr_signbit(x));
    assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);

    mpfr_set_d(x, -1.5, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_log1p(x, x, MPFR_RNDN) == 0);
    assert(mpfr_nan_p(x) && mpfr_flags_save() == MPFR_FLAGS_NAN);
    mpfr_clear_flags();
    mpfr_clear(x);
}

/* Exercise MPFR's zero-denominator extension without canonicalizing q. */
static void check_rationals(void) {
    mpfr_t x;
    mpq_t q;
    mpfr_init2(x, 21);
    mpq_init(q);
    mpfr_set_zero(x, -1);
    mpfr_clear_flags();
    assert(mpfr_add_z(x, x, mpq_numref(q), MPFR_RNDN) == 0);
    assert(mpfr_zero_p(x) && mpfr_signbit(x));
    assert(mpfr_sub_q(x, x, q, MPFR_RNDN) == 0);
    assert(mpfr_zero_p(x) && mpfr_signbit(x) && mpfr_flags_save() == 0);

    mpz_set_ui(mpq_denref(q), 0);
    for (int sign = -1; sign <= 1; sign += 2) {
        mpz_set_si(mpq_numref(q), sign);
        mpfr_clear_flags();
        mpfr_set_inexflag();
        assert(mpfr_set_q(x, q, MPFR_RNDN) == 0);
        assert(mpfr_inf_p(x) && mpfr_sgn(x) == sign && mpfr_cmp_q(x, q) == 0);
        assert(mpfr_add_q(x, x, q, MPFR_RNDD) == 0);
        assert(mpfr_inf_p(x) && mpfr_sgn(x) == sign);
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
        assert(mpfr_sub_q(x, x, q, MPFR_RNDN) == 0 && mpfr_nan_p(x));
        assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_NAN));

        mpfr_clear_flags();
        mpfr_set_si(x, -1, MPFR_RNDN);
        assert(mpfr_div_q(x, x, q, MPFR_RNDN) == 0);
        assert(mpfr_zero_p(x) && !!mpfr_signbit(x) == (sign > 0));
        assert(mpfr_flags_save() == 0);
        assert(mpfr_mul_q(x, x, q, MPFR_RNDN) == 0 && mpfr_nan_p(x));
        assert(mpfr_flags_save() == MPFR_FLAGS_NAN);

        mpfr_clear_flags();
        mpfr_set_si(x, -1, MPFR_RNDN);
        assert(mpfr_mul_q(x, x, q, MPFR_RNDN) == 0);
        assert(mpfr_inf_p(x) && mpfr_sgn(x) == -sign);
        assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);
    }
    mpz_set_ui(mpq_numref(q), 0);
    mpfr_clear_flags();
    assert(mpfr_cmp_q(x, q) == 0 && mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    assert(mpfr_mul_q(x, x, q, MPFR_RNDN) == 0 && mpfr_nan_p(x));
    assert(mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    mpfr_clear_flags();
    mpq_clear(q);
    mpfr_clear(x);
}

static void check_tiny(void) {
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    mpfr_t y, x;
    mpfr_init2(y, 45);
    mpfr_init2(x, 30);

    /* A tiny cubic correction moves asin away from zero. */
    assert(mpfr_set_str(y, "-0.100111110000001000110110111110000000000000000E-74",
                        2, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_asin(x, y, MPFR_RNDZ) > 0 && mpfr_equal_p(x, y));
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_tan(x, y, MPFR_RNDN) > 0 && mpfr_equal_p(x, y));

    /* Just below the midpoint, sin rounds down. Cos rounds up to 1.
     * The two ternary signs are encoded as 2 + 4 in the paired call. */
    mpfr_set_prec(y, 3);
    mpfr_set_prec(x, 2);
    assert(mpfr_set_ui_2exp(y, 7, -60, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_sin_cos(x, y, y, MPFR_RNDN) == 6);
    assert(mpfr_cmp_ui_2exp(x, 6, -60) == 0 && mpfr_cmp_ui(y, 1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* Just below the smallest magnitude, underflow depends on whether
     * rounding the significand first brings it back into range. */
    mpfr_set_prec(y, 2);
    mpfr_set_prec(x, 22);
    assert(mpfr_set_emin(-95) == 0);
    for (int sign = -1; sign <= 1; sign += 2) {
        assert(mpfr_set_si_2exp(y, sign, -96, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        mpfr_set_divby0();
        assert(sign * mpfr_sin(x, y, MPFR_RNDZ) < 0 && mpfr_zero_p(x));
        assert(!!mpfr_signbit(x) == (sign < 0));
        assert(mpfr_flags_save() ==
               (MPFR_FLAGS_DIVBY0 | MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
        mpfr_clear_flags();
        assert(sign * mpfr_sin(x, y, MPFR_RNDN) > 0 && mpfr_equal_p(x, y));
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    }

    /* The temporary 1 is out of range. Its predecessor is in range. */
    assert(mpfr_set_emax(0) == 0);
    mpfr_clear_flags();
    assert(mpfr_cos(x, y, MPFR_RNDD) < 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_cmp_ui_2exp(x, (1UL << 22) - 1, -22) == 0);

    mpfr_set_prec(x, 12);
    assert(mpfr_set_si_2exp(y, 1, -6, MPFR_RNDN) == 0);
    assert(mpfr_set_emin(-5) == 0 && mpfr_set_emax(-5) == 0);
    mpfr_clear_flags();
    assert(mpfr_atan(x, y, MPFR_RNDN) > 0 && mpfr_equal_p(x, y));
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);
    mpfr_clears(x, y, (mpfr_ptr)0);
}

/* MPFR detects underflow after rounding to the destination precision
 * with an unbounded exponent. A carry can bring the result into range. */
static void check_rounding_range(void) {
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    mpfr_t a, b, out;
    mpfr_inits2(3, a, b, out, (mpfr_ptr)0);
    assert(mpfr_set_emin(0) == 0);
    mpfr_set_d(a, 0.75, MPFR_RNDN);
    mpfr_set_d(b, 0.625, MPFR_RNDN);
    /* 15/32 is halfway between 7/16 and 1/2 at three bits. */
    for (int sign = 1; sign >= -1; sign -= 2) {
        mpfr_setsign(a, a, sign < 0, MPFR_RNDN);
        mpfr_clear_flags();
        mpfr_set_erangeflag();
        assert(sign * mpfr_mul(out, a, b, MPFR_RNDN) > 0);
        assert(mpfr_cmp_d(out, sign * 0.5) == 0);
        assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
        mpfr_clear_flags();
        assert(sign * mpfr_mul(out, a, b, MPFR_RNDZ) < 0);
        assert(mpfr_zero_p(out) && !!mpfr_signbit(out) == (sign < 0));
        assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    }

    assert(mpfr_set_emin(2) == 0);
    mpfr_set_ui(a, 2, MPFR_RNDN);
    for (int p = 1; p <= 2; ++p) {
        mpfr_set_prec(out, p);
        mpfr_clear_flags();
        assert(mpfr_sqrt(out, a, MPFR_RNDA) > 0 && mpfr_equal_p(out, a));
        assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | (p == 1 ? 0 : MPFR_FLAGS_UNDERFLOW)));
    }
    assert(mpfr_set_emin(low) == 0);

    /* The tiny excess above 1 determines the ternary result. */
    mpfr_set_prec(b, 256);
    mpfr_set_ui(b, 1, MPFR_RNDN);
    mpfr_nextabove(b);
    mpfr_clear_flags();
    assert(mpfr_sqrt(out, b, MPFR_RNDN) < 0 && mpfr_cmp_ui(out, 1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    assert(mpfr_set_emax(2) == 0);
    mpfr_set_ui(b, 3, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_fma(out, a, b, a, MPFR_RNDF) > 0);
    assert(mpfr_inf_p(out) && !mpfr_signbit(out));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emax(high) == 0);

    /* Dense significands wider than the decimal expansion limit.
     * (1 - 2^-p)(1 + 2^(1-p)) lies just below the midpoint above 1. */
    mpfr_set_prec(a, 100001);
    mpfr_set_prec(b, 100001);
    mpfr_set_ui(a, 1, MPFR_RNDN);
    mpfr_set_ui(b, 1, MPFR_RNDN);
    mpfr_nextbelow(a);
    mpfr_nextabove(b);
    mpfr_clear_flags();
    assert(mpfr_mul(a, a, b, MPFR_RNDN) < 0 && mpfr_cmp_ui(a, 1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    mpfr_clear_flags();
    mpfr_clears(a, b, out, (mpfr_ptr)0);
}

static void check_scaled_arithmetic(void) {
    mpfr_t a, b, v;
    mpfr_init2(a, 384);
    mpfr_init2(b, 53);
    mpfr_init2(v, 24);

    /* The last input bit determines whether the quotient is exact. */
    mpfr_set_ui(a, 3, MPFR_RNDN);
    mpfr_nextbelow(a);
    mpfr_set_ui(b, 3, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_div(v, a, b, MPFR_RNDU) > 0 && mpfr_cmp_ui(v, 1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* 2^k mod 3 is 2 for odd k. Keep the dividend sign, even at zero. */
    mpfr_set_si_2exp(a, -1, 1000001, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_fmod(v, a, b, MPFR_RNDN) == 0 && mpfr_cmp_si(v, -2) == 0);
    mpfr_set_ui(b, 2, MPFR_RNDN);
    assert(mpfr_fmod(a, a, b, MPFR_RNDN) == 0 && mpfr_zero_p(a) && mpfr_signbit(a));
    assert(mpfr_flags_save() == 0);

    /* For integer subtraction, 0 - (+0) is the negation of +0. */
    mpfr_set_zero(a, 1);
    assert((mpfr_ui_sub)(a, 0, a, MPFR_RNDN) == 0 && mpfr_zero_p(a) && mpfr_signbit(a));
    mpfr_set_si(b, -7, MPFR_RNDN);
    assert(mpfr_agm(v, a, b, MPFR_RNDN) == 0 && mpfr_zero_p(v) && !mpfr_signbit(v));
    assert(mpfr_flags_save() == 0);

    /* Large root degree and residual exponent, with an in-place result. */
    mpfr_set_ui_2exp(v, 1, -200000, MPFR_RNDN);
    assert(mpfr_rootn_ui(v, v, 400000, MPFR_RNDN) < 0);
    assert(mpfr_cmp_d(v, 0x1.6a09e6p-1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    mpfr_clear_flags();
    mpfr_clears(a, b, v, (mpfr_ptr)0);
}

static void power_limits(void) {
    mpfr_t x, y, z;
    mpfr_init2(x, 256);
    mpfr_init2(y, 53);
    mpfr_init2(z, 8);
    mpfr_set_si(x, -2, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_pow_ui(z, x, 65537, MPFR_RNDN) == 0);
    assert(mpfr_cmp_si_2exp(z, -1, 65537) == 0 && mpfr_flags_save() == 0);
    mpfr_set_ui_2exp(x, 1, -104, MPFR_RNDN);
    mpfr_set_d(y, 0.5, MPFR_RNDN);
    assert(mpfr_pow(z, x, y, MPFR_RNDZ) == 0);
    assert(mpfr_cmp_ui_2exp(z, 1, -52) == 0 && mpfr_flags_save() == 0);
    mpfr_set_zero(x, -1);
    assert(mpfr_pow_si(x, x, -17, MPFR_RNDN) == 0);
    assert(mpfr_inf_p(x) && mpfr_signbit(x));
    assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);

    /* The first argument above -19 maps just above the midpoint
     * between zero and the minimum positive value at emin = -17. */
    mpfr_exp_t low = mpfr_get_emin();
    mpfr_set_si(x, -19, MPFR_RNDN);
    mpfr_nextabove(x);
    assert(mpfr_set_emin(-17) == 0);
    mpfr_clear_flags();
    assert(mpfr_exp2(z, x, MPFR_RNDN) > 0);
    assert(mpfr_cmp_ui_2exp(z, 1, -18) == 0);
    assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_UNDERFLOW));
    assert(mpfr_set_emin(low) == 0);
    mpfr_clear_flags();
    mpfr_clears(x, y, z, (mpfr_ptr)0);
}

static void check_hyperbolic(void) {
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    mpfr_t x, y;
    mpfr_init2(x, 259);
    mpfr_init2(y, 3);
    /* asinh(3/4) = log(2) fits in [0,0] even though 2 does not. */
    mpfr_set_d(x, 0.75, MPFR_RNDN);
    assert(mpfr_set_emin(0) == 0 && mpfr_set_emax(0) == 0);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    assert(mpfr_asinh(y, x, MPFR_RNDN) > 0 && mpfr_cmp_d(y, 0.75) == 0);
    assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
    assert(mpfr_get_emin() == 0 && mpfr_get_emax() == 0);
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);

    mpfr_set_si(x, -128, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_expm1(y, x, MPFR_RNDN) < 0 && mpfr_cmp_si(y, -1) == 0);
    assert(mpfr_tanh(y, x, MPFR_RNDU) > 0 && mpfr_cmp_d(y, -0.875) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* For t = 3*2^-128, sinh(t - t^3/6) is just below t. */
    mpfr_set_ui_2exp(x, 3, -128, MPFR_RNDN);
    mpfr_set_prec(y, 4);
    mpfr_set_ui_2exp(y, 9, -385, MPFR_RNDN);
    assert(mpfr_sub(x, x, y, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_sinh(y, x, MPFR_RNDU) > 0);
    assert(mpfr_cmp_ui_2exp(y, 3, -128) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    mpfr_clears(x, y, (mpfr_ptr)0);
}

static void trig_ranges(void) {
    mpfr_exp_t low = mpfr_get_emin();
    mpfr_t x, y;
    mpfr_inits2(24, x, y, (mpfr_ptr)0);

#ifdef NUMKIT_MPFR_STANDALONE
    /* The private adapter lacks the unit-angle entry points. Even a
     * displacement below the guard precision must affect directed rounding. */
    mpfr_t a, d;
    mpfr_inits2(800, a, d, (mpfr_ptr)0);
    assert(mpfr_set_ui_2exp(d, 1, -760, MPFR_RNDN) == 0);
    assert(mpfr_add_ui(a, d, 1, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(y, 45, MPFR_RNDN) == 0);
    mpfr_nextabove(y);
    assert(mpfr_atanu(x, a, 360, MPFR_RNDU) > 0 && mpfr_equal_p(x, y));
    assert(mpfr_neg(a, a, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(d, 1, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(y, 135, MPFR_RNDN) == 0);
    mpfr_nextabove(y);
    assert(mpfr_atan2u(x, d, a, 360, MPFR_RNDU) > 0 && mpfr_equal_p(x, y));
    assert(mpfr_add_ui(a, a, 2, MPFR_RNDN) == 0);
    assert(mpfr_neg(a, a, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(y, 180, MPFR_RNDN) == 0);
    mpfr_nextbelow(y);
    assert(mpfr_acosu(x, a, 360, MPFR_RNDD) < 0 && mpfr_equal_p(x, y));
    mpfr_clears(a, d, (mpfr_ptr)0);
#endif

    /* Large integer argument, independently rounded by MPFR 4.2.1. */
    assert(mpfr_set_ui_2exp(x, 1, 262142, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_sin_cos(x, y, x, MPFR_RNDN) == 10);
    assert(mpfr_cmp_d(x, -0x1.c70d6ap-3) == 0 && mpfr_cmp_d(y, -0x1.f3338ap-1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* Keep the correction to the exact leading term in cot and atan2. */
    assert(mpfr_set_ui_2exp(x, 1, -256, MPFR_RNDN) == 0);
    assert(mpfr_cot(y, x, MPFR_RNDZ) < 0 && mpfr_cmp_d(y, 0x1.fffffep+255) == 0);
    assert(mpfr_set_ui_2exp(x, 3, -82, MPFR_RNDN) == 0);
    assert(mpfr_set_ui_2exp(y, 3, -2, MPFR_RNDN) == 0);
    assert(mpfr_atan2(x, x, y, MPFR_RNDU) > 0 && mpfr_cmp_ui_2exp(x, 1, -80) == 0);

    /* The temporary sine is smaller than the restricted minimum. */
    assert(mpfr_set_ui(x, 4, MPFR_RNDN) == 0 && mpfr_set_emin(2) == 0);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    assert(mpfr_csc(y, x, MPFR_RNDZ) > 0 && mpfr_zero_p(y) && mpfr_signbit(y));
    assert(mpfr_flags_save() ==
           (MPFR_FLAGS_ERANGE | MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emin(low) == 0);
    mpfr_clears(x, y, (mpfr_ptr)0);
}

static void check_sparse_sum(void) {
    mpfr_t big, neg, one, tiny, result;
    mpfr_inits2(8, big, neg, one, tiny, result, (mpfr_ptr)0);
    mpfr_set_ui_2exp(big, 1, 600000, MPFR_RNDN);
    mpfr_neg(neg, big, MPFR_RNDN);
    mpfr_set_ui(one, 1, MPFR_RNDN);
    mpfr_set_ui_2exp(tiny, 1, -600000, MPFR_RNDN);
    mpfr_ptr terms[] = {tiny, big, one, neg};
    mpfr_clear_flags();
    assert(mpfr_sum(result, terms, 4, MPFR_RNDU) > 0);
    assert(mpfr_cmp_ui_2exp(result, 129, -7) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    mpfr_neg(tiny, tiny, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_sum(big, terms, 4, MPFR_RNDD) < 0);
    assert(mpfr_cmp_ui_2exp(big, 255, -8) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    /* MPFR 4.2.1 chooses the minimum magnitude on faithful underflow. */
    mpfr_exp_t low = mpfr_get_emin();
    assert(mpfr_set_emin(0) == 0);
    mpfr_ptr cancel[] = {one, one, neg};
    for (int sign = -1; sign <= 1; sign += 2) {
        mpfr_set_d(one, sign * 0.5, MPFR_RNDN);
        mpfr_set_d(neg, -sign * 0.875, MPFR_RNDN);
        mpfr_clear_flags();
        assert(sign * mpfr_sum(result, cancel, 3, MPFR_RNDF) > 0);
        assert(mpfr_equal_p(result, one));
        assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    }
    assert(mpfr_set_emin(low) == 0);
    mpfr_clear_flags();
    mpfr_clears(big, neg, one, tiny, result, (mpfr_ptr)0);
}

#ifdef NUMKIT_MPFR_STANDALONE
/* A deterministic GMP state for testing prefix extension. Each step adds
 * delta to the top 17 bits, exactly the first two block sizes at p=1.
 * Check the number of blocks consumed as well as the rounded result. */
static void check_deviate(int (*draw)(mpfr_ptr, gmp_randstate_t, mpfr_rnd_t),
                          unsigned long first, unsigned long second, int blocks,
                          mpfr_rnd_t r, int sign, int direction, long exponent,
                          mpfr_flags_t range) {
    unsigned long mask = (1UL << 17) - 1;
    unsigned long delta = (second - first) & mask;
    mpz_t one;
    mpz_init_set_ui(one, 1);
    gmp_randstate_t state;
    gmp_randinit_lc_2exp(state, one, delta << 17, 34);
    gmp_randseed_ui(state, ((first - delta) & mask) << 17);
    mpfr_t y;
    mpfr_init2(y, 1);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    int t = draw(y, state, r);
    assert(direction * t > 0 && (mpfr_signbit(y) != 0) == (sign < 0));
    assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT | range));
    if (range == MPFR_FLAGS_UNDERFLOW && sign * direction < 0) assert(mpfr_zero_p(y));
    else if (range == MPFR_FLAGS_OVERFLOW && sign * direction > 0) assert(mpfr_inf_p(y));
    else assert(mpfr_cmp_si_2exp(y, sign, exponent) == 0);
    mpz_urandomb(one, state, 17);
    assert(mpz_cmp_ui(one, (first + blocks * delta) & mask) == 0);
    mpfr_clear(y);
    mpz_clear(one);
    gmp_randclear(state);
    mpfr_clear_flags();
}

static void check_erandom_cell(unsigned long first, unsigned long second,
                               mpfr_rnd_t r, int direction, long exponent,
                               mpfr_flags_t range) {
    check_deviate(mpfr_erandom, first, second, 2, r, 1, direction, exponent, range);
}

static void check_erandom(void) {
    /* Arb bounds give 2^34 exp(−1.5) = 29246 * 2^17 + 15250.3549...
     * At one bit 1.5 is the midpoint between 1 and 2. */
    check_erandom_cell(29246, 15249, MPFR_RNDN, 1, 1, 0);
    check_erandom_cell(29246, 15251, MPFR_RNDN, -1, 0, 0);
    /* An all-zero or all-one first block must be extended. The first
     * cell gives 33 ln 2 < y < 34 ln 2. The second gives y just below
     * 2^−17. Check the two directed neighbors and the faithful choice. */
    check_erandom_cell(0, 1, MPFR_RNDF, -1, 4, 0);
    check_erandom_cell(0, 1, MPFR_RNDA, 1, 5, 0);
    check_erandom_cell(131071, 1, MPFR_RNDU, 1, -17, 0);
    check_erandom_cell(131071, 1, MPFR_RNDZ, -1, -18, 0);

    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(-2) == 0 && mpfr_set_emax(1) == 0);
    check_erandom_cell(0, 1, MPFR_RNDN, 1, 0, MPFR_FLAGS_OVERFLOW);
    check_erandom_cell(0, 1, MPFR_RNDD, -1, 0, MPFR_FLAGS_OVERFLOW);
    check_erandom_cell(131071, 1, MPFR_RNDN, -1, 0, MPFR_FLAGS_UNDERFLOW);
    check_erandom_cell(131071, 1, MPFR_RNDU, 1, -3, MPFR_FLAGS_UNDERFLOW);
    assert(mpfr_get_emin() == -2 && mpfr_get_emax() == 1);
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);
}

static void check_nrandom(void) {
    /* Both rectangles cross the circle. Extending the first pair puts
     * Z in (−0.00440, −0.00439). The second ends outside, so consume a
     * new pair giving Z in (0.9953, 0.9955). */
    check_deviate(mpfr_nrandom, 12000, 103336, 4, MPFR_RNDN, -1, 1, -8, 0);
    check_deviate(mpfr_nrandom, 12000, 103337, 6, MPFR_RNDF, 1, 1, 0, 0);
    /* Refinement on either side of the one-bit midpoint −1.5. Arb
     * bounds after 34 bits put Z in (−1.500042, −1.500041) and
     * (−1.499999, −1.499998) respectively. */
    check_deviate(mpfr_nrandom, 40000, 81393, 4, MPFR_RNDN, -1, -1, 1, 0);
    check_deviate(mpfr_nrandom, 40000, 81394, 4, MPFR_RNDN, -1, 1, 0, 0);

    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(-2) == 0 && mpfr_set_emax(1) == 0);
    /* Cells touching the axis and near the origin, respectively. */
    check_deviate(mpfr_nrandom, 65535, 59536, 4, MPFR_RNDU, -1, 1, 0, MPFR_FLAGS_UNDERFLOW);
    check_deviate(mpfr_nrandom, 65535, 59536, 4, MPFR_RNDD, -1, -1, -3, MPFR_FLAGS_UNDERFLOW);
    check_deviate(mpfr_nrandom, 65534, 65537, 2, MPFR_RNDZ, -1, 1, 0, MPFR_FLAGS_OVERFLOW);
    check_deviate(mpfr_nrandom, 65534, 65537, 2, MPFR_RNDA, -1, -1, 0, MPFR_FLAGS_OVERFLOW);
    assert(mpfr_get_emin() == -2 && mpfr_get_emax() == 1);
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);
}

static void check_grandom(void) {
    /* At one bit the first two blocks give a normal in (−1.519, −1.518)
     * and the next two give one in (0.030, 0.032). In this range the
     * first overflows and the second underflows in every mode. */
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(-1) == 0 && mpfr_set_emax(0) == 0);
    mpz_t z;
    mpz_init_set_ui(z, 1);
    gmp_randstate_t state;
    gmp_randinit_lc_2exp(state, z, 41559UL << 17, 34);
    mpfr_t x, y;
    mpfr_inits2(1, x, y, (mpfr_ptr)0);
    for (int pair = 0; pair <= 1; pair++) {
        for (int r = MPFR_RNDN; r <= MPFR_RNDF; r++) {
            gmp_randseed_ui(state, ((39129UL - 41559UL) & 131071UL) << 17);
            mpfr_clear_flags();
            mpfr_set_erangeflag();
            int t = mpfr_grandom(x, pair ? y : NULL, state, r);
            int a = r == MPFR_RNDU || r == MPFR_RNDZ ? 1 : 2;
            int b = r == MPFR_RNDU || r == MPFR_RNDA ? 1 : 2;
            assert(t == a + (pair ? 4 * b : 0));
            assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_ERANGE |
                   MPFR_FLAGS_OVERFLOW | (pair ? MPFR_FLAGS_UNDERFLOW : 0)));
            assert(mpfr_signbit(x));
            assert(a == 1 ? mpfr_cmp_si_2exp(x, -1, -1) == 0 : mpfr_inf_p(x));
            if (pair) {
                assert(!mpfr_signbit(y));
                assert(b == 1 ? mpfr_cmp_ui_2exp(y, 1, -2) == 0 : mpfr_zero_p(y));
            }
            mpz_urandomb(z, state, 17);
            assert(mpz_cmp_ui(z, pair ? 74293 : 122247) == 0);
        }
    }
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);
    mpfr_clear_flags();
    mpfr_clears(x, y, (mpfr_ptr)0);
    gmp_randclear(state);
    mpz_clear(z);

    /* Different precisions must each use their own prefix length. */
    gmp_randinit_mt(state);
    mpfr_t a, b;
    mpfr_inits2(7, x, a, (mpfr_ptr)0);
    mpfr_inits2(113, y, b, (mpfr_ptr)0);
    gmp_randseed_ui(state, 42);
    assert(mpfr_grandom(x, y, state, MPFR_RNDU) == 5);
    gmp_randseed_ui(state, 42);
    assert(mpfr_nrandom(a, state, MPFR_RNDU) > 0 && mpfr_equal_p(x, a));
    assert(mpfr_nrandom(b, state, MPFR_RNDU) > 0 && mpfr_equal_p(y, b));
    mpfr_clears(x, y, a, b, (mpfr_ptr)0);
    gmp_randclear(state);
    mpfr_clear_flags();
}
#endif

int main(void) {
    check_sparse_sum();
    trig_ranges();
    check_hyperbolic();
    power_limits();
    check_scaled_arithmetic();
    check_rounding_range();
    check_logs();
    check_rationals();
    check_tiny();
#ifdef NUMKIT_MPFR_STANDALONE
    check_erandom();
    check_nrandom();
    check_grandom();
#endif
    mpfr_t a, b, c, v;
    mpfr_inits2(53, a, b, c, v, (mpfr_ptr)0);
    exponent_limits(a, b, v);

    /* Bare special names are ordinary digits above base 16. */
    assert(mpfr_set_str(a, "inf", 36, MPFR_RNDN) == 0 && mpfr_cmp_ui(a, 24171) == 0);
    assert(mpfr_set_str(a, "nan", 36, MPFR_RNDN) == 0 && mpfr_cmp_ui(a, 30191) == 0);
    assert(mpfr_set_str(a, "@inf@", 36, MPFR_RNDN) == 0 && mpfr_inf_p(a));
    assert(mpfr_set_str(a, "nan", 16, MPFR_RNDN) == 0 && mpfr_nan_p(a));

    mpfr_set_zero(a, -1);
    for (unsigned n = 1; n <= 4; ++n) {
        assert(mpfr_rootn_ui(v, a, n, MPFR_RNDN) == 0 && mpfr_zero_p(v));
        assert((mpfr_signbit(v) != 0) == (int)(n % 2));
    }

    /* A faithful approximation can err in either direction at a midpoint. */
    mpfr_set_d(a, 1.75, MPFR_RNDN);
    assert(!mpfr_can_round(a, 8, MPFR_RNDF, MPFR_RNDN, 2));
    assert(mpfr_can_round(a, 8, MPFR_RNDD, MPFR_RNDN, 2));

    for (int sign = -1; sign <= 1; sign += 2) {
        /* The previous rounding direction resolves a second-rounding tie
         * halfway between zero and the new smallest positive magnitude. */
        mpfr_exp_t saved = mpfr_get_emin();
        mpfr_set_d(a, sign * 0.25, MPFR_RNDN);
        assert(mpfr_set_emin(0) == 0);
        mpfr_clear_flags();
        assert(sign * mpfr_check_range(a, -sign, MPFR_RNDN) > 0);
        assert(mpfr_get_d(a, MPFR_RNDN) == sign * 0.5);
        assert(mpfr_underflow_p() && mpfr_inexflag_p());
        assert(mpfr_set_emin(saved) == 0);

        mpfr_set_d(a, sign * 2.5, MPFR_RNDN);
        assert(sign * mpfr_round(v, a) > 0);
        assert(mpfr_cmp_si(v, sign * 3) == 0);
        assert(sign * mpfr_rint(v, a, MPFR_RNDN) < 0);
        assert(mpfr_cmp_si(v, sign * 2) == 0);
    }
    /* 4.75 at two bits rounds directly to 4, via 5 ties-away to 6. */
    mpfr_set_prec(v, 2);
    mpfr_set_d(a, 4.75, MPFR_RNDN);
    assert(mpfr_round(v, a) < 0);
    assert(mpfr_cmp_ui(v, 4) == 0);
    mpfr_set_prec(v, 53);

    mpfr_set_ui_2exp(a, 3, 599999, MPFR_RNDN);
    mpfr_set_ui_2exp(b, 3, -600001, MPFR_RNDN);
    mpfr_set_si(c, -2, MPFR_RNDN);
    assert(mpfr_fma(a, a, b, c, MPFR_RNDN) == 0);
    assert(mpfr_cmp_d(a, 0.25) == 0);

    assert(mpfr_set_str(a, "1e100000000", 10, MPFR_RNDN) == 0);
    assert(mpfr_get_exp(a) == 332192810);
    assert(mpfr_set_str(b, "1e-100000000", 10, MPFR_RNDN) == 0);
    assert(mpfr_get_exp(b) == -332192809);

    mpq_t q;
    mpq_init(q);
    mpq_set_ui(q, 4097, 1);
    mpfr_set_si_2exp(a, -1, -550, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_add_q(a, a, q, MPFR_RNDU) > 0);
    assert(mpfr_cmp_ui(a, 4097) == 0 && mpfr_inexflag_p());
    mpq_clear(q);

    mpfr_const_euler(v, MPFR_RNDN);
    assert(mpfr_cmp_d(v, 0.57721566490153286061) == 0);
    mpfr_const_catalan(v, MPFR_RNDN);
    assert(mpfr_cmp_d(v, 0.91596559417721901505) == 0);
    mpfr_clears(a, b, c, v, (mpfr_ptr)0);
    mpfr_free_cache();
    puts("Adapter regression cases passed");
    return 0;
}
