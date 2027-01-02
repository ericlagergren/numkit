/* Exercise the same cases against stock MPFR and the private adapter. */
#ifdef NUMKIT_MPFR_STANDALONE
#define _MPFR_NO_DEPRECATED_GRANDOM
#endif
#include <assert.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "standalone-native.h"
#include <mpfr.h>

static uint32_t float_bits(float v) {
    uint32_t bits;
    memcpy(&bits, &v, sizeof(bits));
    return bits;
}

static void check_flt_modes(mpfr_srcptr x, int sign, uint32_t nearest, uint32_t toward,
                            uint32_t away) {
    uint32_t sign_bit = sign < 0 ? 0x80000000u : 0u;
    mpfr_rnd_t to_zero = sign > 0 ? MPFR_RNDD : MPFR_RNDU;
    mpfr_rnd_t away_dir = sign > 0 ? MPFR_RNDU : MPFR_RNDD;
    mpfr_clear_flags();
    assert(float_bits(mpfr_get_flt(x, MPFR_RNDN)) == (sign_bit | nearest));
    assert(float_bits(mpfr_get_flt(x, MPFR_RNDZ)) == (sign_bit | toward));
    assert(float_bits(mpfr_get_flt(x, to_zero)) == (sign_bit | toward));
    assert(float_bits(mpfr_get_flt(x, MPFR_RNDA)) == (sign_bit | away));
    assert(float_bits(mpfr_get_flt(x, away_dir)) == (sign_bit | away));
    assert(mpfr_flags_save() == 0);
}

static void get_flt_cases(void) {
    mpfr_t x, t, narrow;
    mpfr_inits2(64, x, t, (mpfr_ptr)0);
    mpfr_init2(narrow, 1);

    mpfr_set_nan(x);
    mpfr_clear_flags();
    assert(isnan(mpfr_get_flt(x, MPFR_RNDN)));
    assert(mpfr_flags_save() == 0);

    for (int sign = -1; sign <= 1; sign += 2) {
        mpfr_set_inf(x, sign);
        check_flt_modes(x, sign, 0x7f800000u, 0x7f800000u, 0x7f800000u);
        mpfr_set_zero(x, sign);
        check_flt_modes(x, sign, 0x00000000u, 0x00000000u, 0x00000000u);

        /* Normal midpoints and double-rounding traps near 1. */
        assert(mpfr_set_si_2exp(x, sign * ((1L << 24) + 1), -24, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x3f800000u, 0x3f800000u, 0x3f800001u);
        assert(mpfr_set_si_2exp(t, sign, -54, MPFR_RNDN) == 0);
        assert(mpfr_add(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x3f800001u, 0x3f800000u, 0x3f800001u);

        assert(mpfr_set_si_2exp(x, sign * ((1L << 24) + 3), -24, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x3f800002u, 0x3f800001u, 0x3f800002u);
        assert(mpfr_sub(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x3f800001u, 0x3f800001u, 0x3f800002u);

        /* Deep underflow and subnormal midpoints. */
        assert(mpfr_set_si_2exp(x, sign, -2000, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000000u, 0x00000000u, 0x00000001u);
        assert(mpfr_set_si_2exp(x, sign, -151, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000000u, 0x00000000u, 0x00000001u);

        assert(mpfr_set_si_2exp(x, sign, -150, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000000u, 0x00000000u, 0x00000001u);
        assert(mpfr_set_si_2exp(t, sign, -205, MPFR_RNDN) == 0);
        assert(mpfr_add(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000001u, 0x00000000u, 0x00000001u);

        assert(mpfr_set_si_2exp(x, sign, -149, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000001u, 0x00000001u, 0x00000001u);
        assert(mpfr_set_si_2exp(x, sign * 3L, -150, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000002u, 0x00000001u, 0x00000002u);
        assert(mpfr_set_si_2exp(x, sign * 5L, -150, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000002u, 0x00000002u, 0x00000003u);
        assert(mpfr_add(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00000003u, 0x00000002u, 0x00000003u);

        /* Subnormal-to-normal boundary midpoint and double-rounding trap. */
        assert(mpfr_set_si_2exp(x, sign * ((1L << 24) - 1), -150, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x00800000u, 0x007fffffu, 0x00800000u);
        assert(mpfr_set_si_2exp(t, sign, -180, MPFR_RNDN) == 0);
        assert(mpfr_sub(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x007fffffu, 0x007fffffu, 0x00800000u);

        /* Overflow boundary midpoint and double-rounding trap. */
        assert(mpfr_set_si_2exp(x, sign * ((1L << 24) - 1), 104, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x7f7fffffu, 0x7f7fffffu, 0x7f7fffffu);
        assert(mpfr_set_si_2exp(x, sign * ((1L << 25) - 1), 103, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x7f800000u, 0x7f7fffffu, 0x7f800000u);
        assert(mpfr_set_si_2exp(t, sign, 73, MPFR_RNDN) == 0);
        assert(mpfr_sub(x, x, t, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x7f7fffffu, 0x7f7fffffu, 0x7f800000u);
        assert(mpfr_set_si_2exp(x, sign, 200, MPFR_RNDN) == 0);
        check_flt_modes(x, sign, 0x7f800000u, 0x7f7fffffu, 0x7f800000u);

        /* Minimal 1-bit precision subnormal boundary values. */
        assert(mpfr_set_si_2exp(narrow, sign, -150, MPFR_RNDN) == 0);
        check_flt_modes(narrow, sign, 0x00000000u, 0x00000000u, 0x00000001u);
        assert(mpfr_set_si_2exp(narrow, sign, -149, MPFR_RNDN) == 0);
        check_flt_modes(narrow, sign, 0x00000001u, 0x00000001u, 0x00000001u);
    }

    mpfr_clears(x, t, narrow, (mpfr_ptr)0);
}

#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_GAMMA_INC)
static void check_large_gamma_inc(void) {
    mpfr_t a, x;
    mpfr_inits2(1, a, x, (mpfr_ptr)0);
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    /* Arb gives 1.13249299465643... * 2^790451976. This fits the
     * default range. At the last binade only an upward carry overflows.
     * With emax one lower all modes overflow. */
    const mpfr_exp_t e = 790451976;
    const mpfr_exp_t limits[] = {high, e + 1, e};
    assert(mpfr_set_ui_2exp(x, 1, -25, MPFR_RNDN) == 0);
    for (int j = 0; j < 3; ++j) {
        assert(mpfr_set_emax(limits[j]) == 0);
        for (int r = MPFR_RNDN; r <= MPFR_RNDA; ++r) {
            int up = r == MPFR_RNDU || r == MPFR_RNDA;
            int overflow = j == 2 || (j == 1 && up);
            int inf = overflow && (r == MPFR_RNDN || up);
            assert(mpfr_set_ui_2exp(a, 1, 25, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            mpfr_set_erangeflag();
            int t = mpfr_gamma_inc(a, a, x, r);
            assert((up || inf) ? t > 0 : t < 0);
            assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_ERANGE |
                   (overflow ? MPFR_FLAGS_OVERFLOW : 0)));
            assert(!mpfr_signbit(a));
            assert(inf ? mpfr_inf_p(a) : mpfr_cmp_ui_2exp(a, 1, e + up - (j == 2)) == 0);
        }
    }
    assert(mpfr_set_emax(high) == 0);
    /* The fractional parts in units of the last place are 0.49989355...
     * and 0.50013455..., on opposite sides of a midpoint. */
    mpfr_set_prec(a, 53);
    mpfr_set_prec(x, 53);
    const unsigned long shapes[] = {33550655, 33556290};
    const unsigned long values[] = {6308756415519956UL, 5369372259496023UL};
    const mpfr_exp_t exponents[] = {790357552, 790498427};
    for (int j = 0; j < 2; ++j) {
        assert(mpfr_set_ui(a, shapes[j], MPFR_RNDN) == 0);
        assert(mpfr_set_ui_2exp(x, 1, -25, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        int t = mpfr_gamma_inc(x, a, x, MPFR_RNDN);
        assert(j ? t > 0 : t < 0);
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
        assert(mpfr_cmp_ui_2exp(x, values[j], exponents[j] - 53) == 0);
    }
#ifdef NUMKIT_MPFR_STANDALONE
    /* The lower-tail bound is independent of the exponent gap. */
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    assert(mpfr_set_ui_2exp(x, 1, mpfr_get_emin() - 1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(x, a, x, MPFR_RNDF) > 0);
    assert(mpfr_cmp_ui_2exp(x, values[1], exponents[1] - 53) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_set_emin(low) == 0);
#endif
    assert(mpfr_get_emin() == low && mpfr_get_emax() == high);
    mpfr_clear_flags();
    mpfr_clears(a, x, (mpfr_ptr)0);
}

static void check_small_gamma_inc(void) {
    mpfr_t a, x;
    mpfr_init2(a, 24);
    mpfr_init2(x, 53);
    mpfr_set_zero(a, 1);
    assert(mpfr_set_ui_2exp(x, 1, -8, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(x, a, x, MPFR_RNDN) < 0);
    assert(mpfr_cmp_ui_2exp(x, 5597821460093969UL, -50) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* The first small argument in the stock negative integer loop. */
    mpz_t m;
    mpz_init(m);
    mpfr_set_prec(x, 73);
    assert(mpfr_set_si(a, -2, MPFR_RNDN) == 0);
    assert(mpfr_set_ui_2exp(x, 639048726998157UL, -52, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(x, a, x, MPFR_RNDZ) < 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    assert(mpfr_get_z_2exp(m, x) == -68);
    mpz_t expected;
    mpz_init(expected);
    assert(mpz_set_str(expected, "5680467606503042351490", 10) == 0);
    assert(mpz_cmp(m, expected) == 0);
    mpz_clear(expected);

    /* Arb brackets Γ(−2,x) on opposite sides of 13380682.5 × 2^-19
     * at consecutive dyadics just below 1/8. */
    mpfr_set_prec(x, 85);
    assert(mpz_set_str(m, "4835703245939634952095557", 10) == 0);
    for (int j = 0; j < 2; j++) {
        assert(mpfr_set_si(a, -2, MPFR_RNDN) == 0);
        assert(mpfr_set_z_2exp(x, m, -85, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        mpfr_set_erangeflag();
        int t = mpfr_gamma_inc(a, a, x, MPFR_RNDN);
        assert(j ? t < 0 : t > 0);
        assert(mpfr_cmp_ui_2exp(a, 13380683 - j, -19) == 0);
        assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
        mpz_add_ui(m, m, 1);
    }
    mpz_clear(m);
    mpfr_clears(a, x, (mpfr_ptr)0);
    mpfr_clear_flags();
}

static void check_noninteger_gamma_inc(void) {
    /* Directed stock MPFR 4.2.1 results at 384 bits lie strictly between
     * the listed lower neighbor and its successor, on the same side of
     * their midpoint. Cases include cancellation and large shapes. */
    static const struct {
        mpfr_prec_t prec;
        const char *a, *x, *lower;
        int nearest_up;
    } cases[] = {
        {1, "-0.5", "0.5", "0x1p-1", 0},
        {1, "0.5", "0.5", "0x1p-1", 0},
        {53, "-2.75", "1.5", "0x10395d3d3b74bep-58", 1},
        {53, "1.25", "0.875", "0x1e914d1bd1f326p-54", 0},
        {128, "0.375", "64", "0xef788c6559d8e57196711acf82227433p-224", 0},
        {128, "-0x1.fffffffffffffffffffffffep-1", "12",
              "0x9e86707e41882903391bec8ae4fe91e9p-152", 0},
        {128, "-0x1.fffffffffffffffffffffffep-1", "0.125",
              "0xadf836d33291358f798e0c6d0f1839e0p-125", 0},
        {64, "0", "0.00390625", "0x9f1982fd28e08acep-61", 0},
        {53, "255.75", "1", "0x1feff0442a2bf2p1621", 1},
        {53, "-255.75", "0.875", "0x1008c371461a4cp-12", 0},
    };
    const mpfr_flags_t sticky = MPFR_FLAGS_ERANGE;
    mpfr_t a, x, z, want;
    mpfr_inits2(1, a, x, z, want, (mpfr_ptr)0);
    for (size_t j = 0; j < sizeof cases / sizeof *cases; ++j) {
        mpfr_set_prec(a, cases[j].prec);
        mpfr_set_prec(x, cases[j].prec);
        mpfr_set_prec(z, cases[j].prec);
        mpfr_set_prec(want, cases[j].prec);
        for (int r = MPFR_RNDN; r <= MPFR_RNDA; ++r) {
            int up = r == MPFR_RNDU || r == MPFR_RNDA || (r == MPFR_RNDN && cases[j].nearest_up);
            char *end;
            assert(mpfr_strtofr(a, cases[j].a, &end, 0, MPFR_RNDN) == 0 && !*end);
            assert(mpfr_strtofr(x, cases[j].x, &end, 0, MPFR_RNDN) == 0 && !*end);
            assert(mpfr_strtofr(want, cases[j].lower, &end, 0, MPFR_RNDN) == 0 && !*end);
            if (up) mpfr_nextabove(want);
            mpfr_ptr out = r == MPFR_RNDN ? a : r == MPFR_RNDU ? x : z;
            mpfr_clear_flags();
            mpfr_flags_set(sticky);
            int t = mpfr_gamma_inc(out, a, x, r);
            assert(up ? t > 0 : t < 0);
            assert(mpfr_equal_p(out, want));
            assert(mpfr_flags_save() == (sticky | MPFR_FLAGS_INEXACT));
        }
    }

    /* The reduced operands fit even with thousands of trailing zeros. */
    mpfr_set_prec(a, 8192);
    mpfr_set_prec(x, 8192);
    assert(mpfr_set_si(a, -2, MPFR_RNDN) == 0);
    assert(mpfr_set_ui_2exp(x, 1, -3, MPFR_RNDN) == 0);
    mpfr_set_prec(z, 53);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) > 0);
    assert(mpfr_cmp_ui_2exp(z, 0x19858949a0b7ddUL, -48) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    /* Both signs of a tiny shape round like the limiting logarithmic
     * moment. Subtracting a working-precision power from 1 loses it. */
    for (int sign = -1; sign <= 1; sign += 2) {
        assert(mpfr_set_si_2exp(a, sign, -512, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) < 0);
        assert(mpfr_cmp_ui_2exp(z, 0x19f98d2a1cbfebUL, -52) == 0);
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    }

    /* Consecutive multiples of 2^-96 bracket the x at which the result
     * crosses the one-bit midpoint, 3/16 for a = -1/2 and 3/8 for a = 1/2.
     * Stock MPFR's directed bounds separate all four results from it. */
    const char *mantissas[] = {"f9b0fafe255f636f9a44462e", "c7c326915eb5e53d30ebc658"};
    mpz_t m;
    mpz_init(m);
    mpfr_set_prec(a, 1);
    mpfr_set_prec(x, 96);
    for (int j = 0; j < 2; ++j) {
        assert(mpz_set_str(m, mantissas[j], 16) == 0);
        for (int k = 0; k < 2; ++k) {
            assert(mpfr_set_si_2exp(a, j ? 1 : -1, -1, MPFR_RNDN) == 0);
            assert(mpfr_set_z_2exp(x, m, -96, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            int t = mpfr_gamma_inc(a, a, x, MPFR_RNDN);
            assert(k ? t < 0 : t > 0);
            assert(mpfr_cmp_ui_2exp(a, 1, j - 2 - k) == 0);
            assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
            mpz_add_ui(m, m, 1);
        }
    }
    mpz_clear(m);

    /* At x = 4 the two half-shapes straddle half the minimum. Upward
     * rounding of the larger result reaches the minimum before applying
     * the exponent range. At x = 1/8 and 7/64 the negative half-shape
     * straddles the last-binade midpoint. */
    const mpfr_exp_t emin = mpfr_get_emin(), emax = mpfr_get_emax();
    mpfr_set_prec(z, 1);
    assert(mpfr_set_emin(-5) == 0);
    for (int j = 0; j < 2; ++j) {
        for (int r = MPFR_RNDN; r <= MPFR_RNDA; ++r) {
            int away = r == MPFR_RNDU || r == MPFR_RNDA;
            int up = away || (r == MPFR_RNDN && j);
            assert(mpfr_set_si_2exp(a, j ? 1 : -1, -1, MPFR_RNDN) == 0);
            assert(mpfr_set_ui(x, 4, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            mpfr_flags_set(sticky);
            int t = mpfr_gamma_inc(z, a, x, r);
            assert(up ? t > 0 : t < 0);
            assert(!mpfr_signbit(z));
            assert(up ? mpfr_cmp_ui_2exp(z, 1, -6) == 0 : mpfr_zero_p(z));
            assert(mpfr_flags_save() == (sticky | MPFR_FLAGS_INEXACT |
                   (j && away ? 0 : MPFR_FLAGS_UNDERFLOW)));

            assert(mpfr_set_emax(2) == 0);
            assert(mpfr_set_si_2exp(a, -1, -1, MPFR_RNDN) == 0);
            assert(mpfr_set_ui_2exp(x, 8 - j, -6, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            mpfr_flags_set(sticky);
            t = mpfr_gamma_inc(a, a, x, r);
            assert(up ? t > 0 : t < 0);
            assert(!mpfr_signbit(a));
            assert(up ? mpfr_inf_p(a) : mpfr_cmp_ui(a, 2) == 0);
            assert(mpfr_flags_save() == (sticky | MPFR_FLAGS_INEXACT |
                   (up ? MPFR_FLAGS_OVERFLOW : 0)));
            assert(mpfr_set_emax(emax) == 0);
        }
    }
    assert(mpfr_set_emin(emin) == 0);
    mpfr_clears(a, x, z, want, (mpfr_ptr)0);
    mpfr_clear_flags();
}

static void check_gamma_inc(void) {
    check_small_gamma_inc();
    check_large_gamma_inc();
    check_noninteger_gamma_inc();
    mpfr_t a, x, z;
    mpfr_init2(a, 12);
    mpfr_init2(x, 120);
    mpfr_init2(z, 12);
    mpz_t m;
    mpz_init(m);
    /* Arb at 235 decimal places brackets Gamma(-1,x) on opposite sides
     * of 2432.5 * 2^-14 at these consecutive multiples of 2^-112. */
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    assert(mpz_set_str(m, "5192684888034851742011631884712205", 10) == 0);
    for (int j = 0; j < 2; ++j) {
        assert(mpfr_set_z_2exp(x, m, -112, MPFR_RNDN) == 0);
        for (size_t i = 0; i < sizeof modes / sizeof *modes; ++i) {
            mpfr_rnd_t r = modes[i];
            int up = r == MPFR_RNDU || r == MPFR_RNDA || (r == MPFR_RNDN && !j);
            assert(mpfr_set_si(a, -1, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            mpfr_set_erangeflag();
            int t = mpfr_gamma_inc(a, a, x, r);
            assert(up ? t > 0 : t < 0);
            assert(mpfr_cmp_ui_2exp(a, 2432 + up, -14) == 0);
            assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
        }
        mpz_add_ui(m, m, 1);
    }
    mpz_clear(m);
    mpfr_set_prec(x, 53);
    assert(mpfr_set_si(a, -1, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(x, 1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(x, a, x, MPFR_RNDN) > 0);
    assert(mpfr_cmp_ui_2exp(x, 5350114471857884UL, -55) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(-8) == 0 && mpfr_set_emax(9) == 0);
    for (size_t i = 0; i < sizeof modes / sizeof *modes; ++i) {
        mpfr_rnd_t r = modes[i];
        int away = r == MPFR_RNDU || r == MPFR_RNDA;
        assert(mpfr_set_si(a, -3, MPFR_RNDN) == 0);
        assert(mpfr_set_ui(x, 15, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        int t = mpfr_gamma_inc(z, a, x, r);
        assert(away ? t > 0 : t < 0);
        assert(!mpfr_signbit(z));
        assert(away ? mpfr_cmp_ui_2exp(z, 1, -9) == 0 : mpfr_zero_p(z));
        assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));

        assert(mpfr_set_si(a, -64, MPFR_RNDN) == 0);
        assert(mpfr_set_ui_2exp(x, 1, -2, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        int inf = away || r == MPFR_RNDN;
        t = mpfr_gamma_inc(z, a, x, r);
        assert(inf ? t > 0 : t < 0);
        assert(!mpfr_signbit(z));
        assert(inf ? mpfr_inf_p(z) : mpfr_cmp_ui_2exp(z, 4095, -3) == 0);
        assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    }
    assert(mpfr_set_emax(high) == 0);
    assert(mpfr_set_emin(low) == 0);
#ifdef NUMKIT_MPFR_STANDALONE
    /* Neither sparse exponent can be expanded as a GMP integer. */
    assert(mpfr_set_si(a, -2, MPFR_RNDN) == 0);
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    assert(mpfr_set_ui_2exp(x, 1, mpfr_get_emin() - 1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) > 0 && mpfr_inf_p(z));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_si_2exp(a, -1, -1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) > 0 && mpfr_inf_p(z));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_ui_2exp(x, 1, 63, MPFR_RNDN) == 0);
    assert(mpfr_set_ui_2exp(a, 511, -1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(a, a, x, MPFR_RNDF) < 0 && mpfr_zero_p(a));
    assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_si(a, -2, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) < 0 && mpfr_zero_p(z));
    assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emin(low) == 0);
#endif

    mpfr_set_zero(a, -1);
    mpfr_set_zero(x, 1);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) == 0);
    assert(mpfr_inf_p(z) && mpfr_signbit(z));
    assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);
    mpfr_set_inf(a, -1);
    assert(mpfr_set_ui(x, 1, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) == 0);
    assert(mpfr_zero_p(z) && !mpfr_signbit(z) && !mpfr_flags_save());
    assert(mpfr_neg(x, x, MPFR_RNDN) == 0);
    assert(mpfr_gamma_inc(z, a, x, MPFR_RNDN) == 0 && mpfr_nan_p(z));
    assert(mpfr_flags_save() == MPFR_FLAGS_NAN);
    mpfr_clear_flags();
    mpfr_clears(a, x, z, (mpfr_ptr)0);
}
#endif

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

#ifdef NUMKIT_MPFR_STANDALONE
/* At m = 257 and |y| = 17 the strict upper bound equals half the
 * minimum for emin = -512. Exercise both extreme signed orders too. */
static void check_jn_underflow(void) {
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    const long orders[] = {LONG_MIN, -LONG_MAX, LONG_MAX, -257, 257};
    mpfr_exp_t low = mpfr_get_emin();
    mpfr_t y, minimum;
    mpfr_inits2(53, y, minimum, (mpfr_ptr)0);
    for (size_t j = 0; j < sizeof orders / sizeof orders[0]; ++j) {
        long n = orders[j];
        assert(mpfr_set_emin(n == 257 || n == -257 ? -512 : mpfr_get_emin_min()) == 0);
        for (int input = -1; input <= 1; input += 2) {
            int sign = n % 2 == 0 ? 1 : n < 0 ? -input : input;
            assert(mpfr_set_si_2exp(minimum, sign, mpfr_get_emin() - 1, MPFR_RNDN) == 0);
            for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
                mpfr_rnd_t r = modes[k];
                int outward = r == MPFR_RNDA || r == (sign < 0 ? MPFR_RNDD : MPFR_RNDU);
                assert(mpfr_set_si(y, 17 * input, MPFR_RNDN) == 0);
                mpfr_clear_flags();
                mpfr_set_erangeflag();
                int t = mpfr_jn(y, n, y, r);
                assert((outward ? sign : -sign) * t > 0);
                assert((mpfr_signbit(y) != 0) == (sign < 0));
                assert(outward ? mpfr_equal_p(y, minimum) : mpfr_zero_p(y));
                assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT |
                    MPFR_FLAGS_UNDERFLOW));
            }
        }
    }
    /* J₂(1/8) lies just below 2^-9. Increasing the argument by
     * 2^-12 takes it above. Test the fallback near both thresholds. */
    for (long e = -8; e <= -7; ++e) {
        assert(mpfr_set_emin(e) == 0);
        assert(mpfr_set_si_2exp(minimum, 1, e - 1, MPFR_RNDN) == 0);
        for (int j = 0; j <= 1; ++j) {
            assert(mpfr_set_si_2exp(y, 512 + j, -12, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            int t = mpfr_jn(y, 2, y, MPFR_RNDN);
            if (e == -8 && j) {
                assert(t && mpfr_greater_p(y, minimum));
                assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
            } else {
                int up = e == -8 || j;
                assert((up ? t : -t) > 0);
                assert(up ? mpfr_equal_p(y, minimum) : mpfr_zero_p(y));
                assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_UNDERFLOW));
            }
        }
    }
    mpfr_clears(y, minimum, (mpfr_ptr)0);
    mpfr_clear_flags();
    assert(mpfr_set_emin(low) == 0);
}

/* At either sign of a tiny nonzero argument J0 is strictly below one.
 * At emax = 0 only the modes rounding up to one overflow. */
static void check_tiny_j0(void) {
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    mpfr_t x, one, prev;
    mpfr_inits2(84, x, one, prev, (mpfr_ptr)0);
    assert(mpfr_set_ui(one, 1, MPFR_RNDN) == 0);
    assert(mpfr_set(prev, one, MPFR_RNDN) == 0);
    mpfr_nextbelow(prev);
    for (int sign = -1; sign <= 1; sign += 2) {
        mpfr_set_zero(x, sign);
        mpfr_clear_flags();
        assert(mpfr_j0(x, x, MPFR_RNDN) == 0 && mpfr_equal_p(x, one));
        assert(mpfr_flags_save() == 0);
        for (int narrow = 0; narrow <= 1; ++narrow) {
            assert(mpfr_set_emax(narrow ? 0 : high) == 0);
            for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
                mpfr_rnd_t r = modes[k];
                int up = r != MPFR_RNDD && r != MPFR_RNDZ;
                assert(mpfr_set_si_2exp(x, sign, mpfr_get_emin() - 1, MPFR_RNDN) == 0);
                mpfr_clear_flags();
                mpfr_set_erangeflag();
                int t = mpfr_j0(x, x, r);
                assert((up ? t : -t) > 0);
                if (up && narrow) assert(mpfr_inf_p(x) && !mpfr_signbit(x));
                else assert(mpfr_equal_p(x, up ? one : prev));
                mpfr_flags_t range = up && narrow ? MPFR_FLAGS_OVERFLOW : 0;
                assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_ERANGE | range));
            }
        }
        assert(mpfr_set_emax(high) == 0);
    }
    mpfr_clears(x, one, prev, (mpfr_ptr)0);
    mpfr_clear_flags();
    assert(mpfr_set_emin(low) == 0);
}

/* Midpoints with both lower parities, then the two sides of the
 * underflow threshold and the inward displacement from the minimum. */
static void check_tiny_j1(void) {
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    mpfr_exp_t low = mpfr_get_emin();
    mpfr_t x, y, expected;
    mpfr_inits2(10, y, expected, (mpfr_ptr)0);
    mpfr_init2(x, 2);
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    for (int input = -1; input <= 1; input += 2) {
        for (int order = -1; order <= 1; order += 2) {
            int sign = input * order;
            for (size_t j = 0; j < sizeof modes / sizeof modes[0]; ++j) {
                mpfr_rnd_t r = modes[j];
                int outward = r == MPFR_RNDA || r == (sign < 0 ? MPFR_RNDD : MPFR_RNDU);
                for (int k = 5; k <= 7; k += 2) {
                    assert(mpfr_set_si_2exp(y, input * k, -200000, MPFR_RNDN) == 0);
                    assert(mpfr_set_si_2exp(expected, sign * (k + (outward ? 1 : -1)),
                        -200001, MPFR_RNDN) == 0);
                    mpfr_clear_flags();
                    int t = mpfr_jn(x, order, y, r);
                    assert(mpfr_equal_p(x, expected));
                    assert((outward ? sign : -sign) * t > 0);
                    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
                }
            }
        }
    }
    for (int narrow = 0; narrow <= 1; ++narrow) {
        long e = narrow ? -200000 : mpfr_get_emin_min();
        assert(mpfr_set_emin(e) == 0);
        for (int sign = -1; sign <= 1; sign += 2) {
            assert(mpfr_set_si_2exp(expected, sign, e - 1, MPFR_RNDN) == 0);
            for (size_t j = 0; j < sizeof modes / sizeof modes[0]; ++j) {
                mpfr_rnd_t r = modes[j];
                int outward = r == MPFR_RNDA || r == (sign < 0 ? MPFR_RNDD : MPFR_RNDU);
                for (int k = 0; k < 3; ++k) {
                    /* |y/2| is half the minimum, one input step above
                     * that half, or the minimum itself. */
                    assert(mpfr_set_d(y, sign * (k == 1 ? 513.0 / 1024 : 0.5), MPFR_RNDN) == 0);
                    assert(mpfr_set_exp(y, e + (k == 2)) == 0);
                    mpfr_clear_flags();
                    mpfr_set_erangeflag();
                    int t = mpfr_j1(y, y, r);
                    int min = outward || (r == MPFR_RNDN && k != 0);
                    assert((mpfr_signbit(y) != 0) == (sign < 0));
                    assert(min ? mpfr_equal_p(y, expected) : mpfr_zero_p(y));
                    assert((min ? sign : -sign) * t > 0);
                    mpfr_flags_t range = k == 2 && min ? 0 : MPFR_FLAGS_UNDERFLOW;
                    assert(mpfr_flags_save() == (range | MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
                }
            }
        }
    }
    mpfr_clear_flags();
    assert(mpfr_set_emin(low) == 0);
    mpfr_clears(x, y, expected, (mpfr_ptr)0);
}
#endif

#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_FPIF)
/* Check exports against literal bytes, then import the same record.
 * In particular a stored NaN must preserve its sign and the old flags. */
static void fpif_record(mpfr_ptr x, const unsigned char *bytes, size_t count) {
    FILE *stream = tmpfile();
    assert(stream);
    mpfr_t y;
    mpfr_init2(y, 2);
    mpfr_clear_flags();
    mpfr_set_divby0();
    assert(mpfr_fpif_export(stream, x) == 0);
    rewind(stream);
    for (size_t i = 0; i < count; ++i) assert(fgetc(stream) == bytes[i]);
    assert(fgetc(stream) == EOF && feof(stream));
    rewind(stream);
    assert(mpfr_fpif_import(y, stream) == 0 && ftell(stream) == (long)count);
    assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);
    assert(mpfr_get_prec(x) == mpfr_get_prec(y));
    assert(!!mpfr_signbit(x) == !!mpfr_signbit(y));
    assert(mpfr_nan_p(x) ? mpfr_nan_p(y) : mpfr_equal_p(x, y));
    mpfr_clear(y);
    assert(fclose(stream) == 0);
}

static void check_fpif(void) {
    mpfr_t x;
    mpfr_init2(x, 13);
    /* Exponent -175, the first negative exponent needing two extra bytes. */
    assert(mpfr_set_si_2exp(x, -0x1789, -188, MPFR_RNDN) == 0);
    const unsigned char narrow[] = {0x14, 0xe0, 0x80, 0x80, 0xbc, 0x48};
    fpif_record(x, narrow, sizeof narrow);

    /* A partial limb followed by a complete limb, at exponent +47. */
    mpfr_set_prec(x, 80);
    mpz_t m;
    assert(mpz_init_set_str(m, "923456789abcdeff91ab", 16) == 0);
    assert(mpfr_set_z_2exp(x, m, -33, MPFR_RNDN) == 0);
    mpz_clear(m);
    const unsigned char mixed[] = {
        0x57, 0x5e, 0x91, 0xab, 0xff, 0xde, 0xbc, 0x9a, 0x78, 0x56, 0x34, 0x92
    };
    fpif_record(x, mixed, sizeof mixed);

    mpfr_set_prec(x, 248);
    mpfr_set_zero(x, -1);
    const unsigned char zero[] = {0xff, 0xf7};
    fpif_record(x, zero, sizeof zero);
    mpfr_set_prec(x, 249);
    mpfr_set_inf(x, 1);
    const unsigned char inf[] = {0x00, 0x00, 0x78};
    fpif_record(x, inf, sizeof inf);
    mpfr_set_prec(x, 505);
    mpfr_set_nan(x);
    mpfr_setsign(x, x, 1, MPFR_RNDN);
    const unsigned char nan[] = {0x01, 0x00, 0x01, 0xf9};
    fpif_record(x, nan, sizeof nan);

    /* A bad precision leaves x unchanged. Once precision has been
     * accepted, a bad record instead produces a NaN. */
    const struct {
        unsigned char bytes[10];
        int length, bad_precision;
    } bad[] = {
        {{7, 255, 255, 255, 255, 255, 255, 255, 255}, 9, 1},
        {{23, 122}, 2, 0},                    /* Reserved tag. */
        {{23, 97, 1, 2}, 4, 0},              /* Truncated exponent. */
        {{23, 47, 128}, 3, 0},               /* Truncated significand. */
#ifdef NUMKIT_MPFR_STANDALONE
        {{2, 72, 65, 15, 119}, 5, 1},        /* 1,000,001 bits. */
        {{8, 47, 0}, 3, 0},                  /* Missing high bit. */
        {{8, 47, 129}, 3, 0},                /* Nonzero padding. */
#endif
    };
    for (unsigned i = 0; i < sizeof bad / sizeof *bad; ++i) {
        FILE *stream = tmpfile();
        assert(stream && fwrite(bad[i].bytes, bad[i].length, 1, stream) == 1);
        rewind(stream);
        mpfr_set_prec(x, 17);
        mpfr_set_ui(x, 42, MPFR_RNDN);
        mpfr_clear_flags();
        assert(mpfr_fpif_import(x, stream) != 0);
        if (bad[i].bad_precision) {
            assert(mpfr_get_prec(x) == 17 && mpfr_cmp_ui(x, 42) == 0);
            assert(mpfr_flags_save() == 0);
        } else {
            assert(mpfr_nan_p(x) && mpfr_flags_save() == MPFR_FLAGS_NAN);
        }
        assert(fclose(stream) == 0);
    }
    mpfr_clear_flags();
    mpfr_clear(x);
}
#endif

static void check_tiny(void) {
#ifdef NUMKIT_MPFR_STANDALONE
    check_jn_underflow();
    check_tiny_j0();
    check_tiny_j1();
#endif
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

#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_BETA)
static void check_unit_beta(void) {
    mpfr_t a, b, out;
    mpfr_inits2(21, a, b, out, (mpfr_ptr)0);
    /* First unit-square pair in the stock randomized loop. */
    for (int reverse = 0; reverse < 2; ++reverse) {
        assert(mpfr_set_ui_2exp(a, 1, -1, MPFR_RNDN) == 0);
        assert(mpfr_set_ui_2exp(b, 1, -16, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        mpfr_set_erangeflag();
        int t = reverse ? mpfr_beta(a, b, a, MPFR_RNDD) : mpfr_beta(a, a, b, MPFR_RNDD);
        assert(t < 0 && mpfr_cmp_ui_2exp(a, 1048598, -4) == 0);
        assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
    }

    /* Arb bounds put consecutive dyadics on opposite sides of the
     * midpoint 2684.5 × 2^-9 for B(a,1/2), which decreases with a. */
    mpz_t m;
    mpz_init(m);
    assert(mpz_set_str(m, "748461663327024516888826517833036162115367910954529", 10) == 0);
    mpfr_set_prec(a, 171);
    mpfr_set_prec(out, 12);
    assert(mpfr_set_ui_2exp(b, 1, -1, MPFR_RNDN) == 0);
    for (int j = 0; j < 2; ++j) {
        assert(mpfr_set_z_2exp(a, m, -171, MPFR_RNDN) == 0);
        mpfr_clear_flags();
        int t = mpfr_beta(out, a, b, MPFR_RNDN);
        assert(j ? t < 0 : t > 0);
        assert(mpfr_cmp_ui_2exp(out, 2685 - j, -9) == 0);
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
        mpz_add_ui(m, m, 1);
    }
    mpz_clear(m);

    /* At the denominator limit, B(a,a) lies just below 2/a for tiny a,
     * whereas B(a,1-a) is just above 1/a. Resolve the directions even
     * when nearly all bits of the small correction disappear. */
    mpfr_set_prec(a, 512);
    mpfr_set_prec(b, 512);
    mpfr_set_prec(out, 53);
    assert(mpfr_set_ui_2exp(a, 1, -512, MPFR_RNDN) == 0);
    assert(mpfr_set_ui(b, 1, MPFR_RNDN) == 0);
    mpfr_nextbelow(b);
    mpfr_clear_flags();
    assert(mpfr_beta(out, a, a, MPFR_RNDN) > 0);
    assert(mpfr_cmp_ui_2exp(out, 1, 513) == 0);
    assert(mpfr_beta(out, a, b, MPFR_RNDN) < 0);
    assert(mpfr_cmp_ui_2exp(out, 1, 512) == 0);
    assert(mpfr_beta(out, b, b, MPFR_RNDN) < 0);
    assert(mpfr_cmp_ui(out, 1) == 0);
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);

    mpfr_exp_t high = mpfr_get_emax();
    assert(mpfr_set_emax(512) == 0);
    mpfr_clear_flags();
    assert(mpfr_beta(out, a, b, MPFR_RNDU) > 0 && mpfr_inf_p(out));
    assert(!mpfr_signbit(out));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emax(high) == 0);
    mpfr_clear_flags();
    mpfr_clears(a, b, out, (mpfr_ptr)0);
}

static void check_beta(void) {
    check_unit_beta();
    mpfr_t a, b, out, expected;
    mpfr_inits2(53, a, b, out, expected, (mpfr_ptr)0);
    mpq_t q;
    mpq_init(q);
    const struct {
        long twice_x, n, numerator, denominator;
    } cases[] = {
        {6, 3, 1, 30}, {1, 3, 16, 15}, {-1, 3, -16, 3},
        {-8, 2, 1, 12}, {-10, 3, -1, 30}, {-6, 3, 1, 3}, {-4, 2, 1, 2},
    };
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    for (unsigned i = 0; i < sizeof cases / sizeof *cases; ++i) {
        mpq_set_si(q, cases[i].numerator, cases[i].denominator);
        for (unsigned j = 0; j < sizeof modes / sizeof *modes; ++j) {
            mpfr_rnd_t r = modes[j];
            for (int reverse = 0; reverse <= 1; ++reverse) {
                mpfr_set_si_2exp(a, cases[i].twice_x, -1, MPFR_RNDN);
                mpfr_set_si(b, cases[i].n, MPFR_RNDN);
                mpfr_clear_flags();
                mpfr_set_erangeflag();
                int want = mpfr_set_q(expected, q, r);
                mpfr_flags_t status = mpfr_flags_save();
                mpfr_clear_flags();
                mpfr_set_erangeflag();
                int got = reverse ? mpfr_beta(b, b, a, r) : mpfr_beta(a, a, b, r);
                assert(mpfr_flags_save() == status);
                assert((got > 0) - (got < 0) == (want > 0) - (want < 0));
                assert(mpfr_equal_p(reverse ? b : a, expected));
            }
        }
    }
    mpq_clear(q);

    mpfr_set_si(a, -2, MPFR_RNDN);
    mpfr_set_ui(b, 3, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_beta(out, a, b, MPFR_RNDN) == 0 && mpfr_nan_p(out));
    assert(mpfr_flags_save() == MPFR_FLAGS_NAN);
    mpfr_set_zero(a, -1);
    mpfr_clear_flags();
    assert(mpfr_beta(a, a, b, MPFR_RNDN) == 0 && mpfr_inf_p(a) && mpfr_signbit(a));
    assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);
    mpfr_set_inf(a, -1);
    mpfr_clear_flags();
    assert(mpfr_beta(a, b, a, MPFR_RNDN) == 0 && mpfr_zero_p(a) && mpfr_signbit(a));
    assert(mpfr_flags_save() == 0);

    /* 1/6 underflows and 64/9 overflows with both inputs in range. */
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    mpfr_set_ui(a, 2, MPFR_RNDN);
    assert(mpfr_set_emin(0) == 0);
    mpfr_clear_flags();
    assert(mpfr_beta(out, a, a, MPFR_RNDN) < 0);
    assert(mpfr_zero_p(out) && !mpfr_signbit(out));
    assert(mpfr_flags_save() == (MPFR_FLAGS_UNDERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emin(low) == 0);
    mpfr_set_ui_2exp(b, 1, -3, MPFR_RNDN);
    assert(mpfr_set_emax(2) == 0);
    mpfr_clear_flags();
    assert(mpfr_beta(out, a, b, MPFR_RNDU) > 0 && mpfr_inf_p(out));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    assert(mpfr_set_emax(high) == 0);

#ifdef NUMKIT_MPFR_STANDALONE
    /* Check the factor-count limit independently via a binomial. */
    mpfr_set_ui(a, 4096, MPFR_RNDN);
    mpq_init(q);
    mpz_set_ui(mpq_numref(q), 1);
    mpz_bin_uiui(mpq_denref(q), 8190, 4095);
    mpz_mul_ui(mpq_denref(q), mpq_denref(q), 8191);
    for (unsigned i = 0; i < sizeof modes / sizeof *modes; ++i) {
        int want = mpfr_set_q(expected, q, modes[i]);
        int got = mpfr_beta(out, a, a, modes[i]);
        assert(got * want > 0 && mpfr_equal_p(expected, out));
    }
    mpq_clear(q);

    /* The arguments sum to -1 despite a 4096-bit exponent gap. */
    mpfr_set_prec(a, 4097);
    mpfr_set_si(a, -1, MPFR_RNDN);
    mpfr_nextbelow(a);
    mpfr_set_ui_2exp(b, 1, -4096, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_beta(a, b, a, MPFR_RNDN) == 0 && mpfr_zero_p(a) && !mpfr_signbit(a));
    assert(mpfr_flags_save() == 0);

    /* Equal and opposite tiny inputs cancel without materializing their
     * denominator. B(1,x) at the opposite extreme is a sparse reciprocal. */
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    assert(mpfr_set_emax(mpfr_get_emax_max()) == 0);
    assert(mpfr_set_si_2exp(a, -1, mpfr_get_emin() - 1, MPFR_RNDN) == 0);
    assert(mpfr_neg(b, a, MPFR_RNDN) == 0);
    assert(mpfr_beta(out, a, b, MPFR_RNDN) == 0 && mpfr_zero_p(out));
    mpfr_set_ui(a, 1, MPFR_RNDN);
    assert(mpfr_set_ui_2exp(b, 1, mpfr_get_emax() - 1, MPFR_RNDN) == 0);
    assert(mpfr_beta(b, a, b, MPFR_RNDN) == 0);
    assert(mpfr_cmp_ui_2exp(b, 1, 1 - mpfr_get_emax()) == 0);
    assert(mpfr_flags_save() == 0);
    assert(mpfr_set_emin(low) == 0 && mpfr_set_emax(high) == 0);
#endif
    mpfr_clear_flags();
    mpfr_clears(a, b, out, expected, (mpfr_ptr)0);
}
#endif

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
/* Acb bounds identify the lower 144-bit magnitude and the side of its
 * midpoint. At emax the two signs differ only near the 120th bit. */
static void check_large_li2(void) {
    const struct {
        long e;
        int k;
        const char *m;
        long shift;
        int increment;
    } cases[] = {
#include "standalone-li2-vectors.inc"
    };
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emax(mpfr_get_emax_max()) == 0);
    mpfr_t x, expected;
    mpfr_inits2(144, x, expected, (mpfr_ptr)0);
    mpz_t m;
    mpz_init(m);
    for (size_t j = 0; j < sizeof cases / sizeof cases[0]; ++j) {
        for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
            mpfr_rnd_t r = modes[k];
            int incr = r == MPFR_RNDN ? cases[j].increment : r == MPFR_RNDD || r == MPFR_RNDA;
            assert(mpz_set_str(m, cases[j].m, 10) == 0);
            mpz_add_ui(m, m, incr);
            mpz_neg(m, m);
            assert(mpfr_set_z_2exp(expected, m, cases[j].shift, MPFR_RNDN) == 0);
            assert(mpfr_set_si_2exp(x, cases[j].k, cases[j].e - 2, MPFR_RNDN) == 0);
            mpfr_clear_flags();
            mpfr_set_erangeflag();
            int t = mpfr_li2(x, x, r);
            assert(mpfr_equal_p(x, expected));
            assert((incr ? -t : t) > 0);
            assert(mpfr_flags_save() == (MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
        }
    }
    /* The least significant bit of u has shift -143067. The final
     * displacement is below the Acb bracket width at 144 bits. */
    mpfr_t wide;
    mpfr_init2(wide, 143068);
    assert(mpfr_set_si_2exp(wide, 3, mpfr_get_emax() - 2, MPFR_RNDN) == 0);
    mpfr_nextabove(wide);
    assert(mpfr_min_prec(wide) == 143068);
    mpfr_set_prec(x, 53);
    assert(mpfr_set_si_2exp(expected, -8655072057804175L, 69, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_li2(x, wide, MPFR_RNDN) < 0);
    assert(mpfr_equal_p(x, expected));
    assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
    mpfr_clear(wide);
    /* The argument stays in range even when the result is below emin. */
    assert(mpfr_set_si_2exp(x, -1, mpfr_get_emax() - 1, MPFR_RNDN) == 0);
    assert(mpfr_set_emin(128) == 0);
    mpfr_clear_flags();
    assert(mpfr_li2(x, x, MPFR_RNDN) > 0);
    assert(mpfr_zero_p(x) && mpfr_signbit(x));
    assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_UNDERFLOW));
    assert(mpfr_set_emin(low) == 0);
    assert(mpfr_set_emax(high) == 0);
    mpz_clear(m);
    mpfr_clears(x, expected, (mpfr_ptr)0);
    mpfr_clear_flags();
}

/* Check the first guaranteed Ei overflow and underflow, both signs
 * in place. Test the widest available bounds and a narrower range. */
static void check_large_ei(void) {
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    mpfr_t x, expected;
    mpfr_inits2(53, x, expected, (mpfr_ptr)0);
    for (int narrow = 0; narrow <= 1; ++narrow) {
        assert(mpfr_set_emin(narrow ? -32 : mpfr_get_emin_min()) == 0);
        assert(mpfr_set_emax(narrow ? 70 : mpfr_get_emax_max()) == 0);
        const long exponents[] = {63, 64, mpfr_get_emax()};
        for (size_t j = 0; j < sizeof exponents / sizeof exponents[0]; ++j) {
            for (int sign = -1; sign <= 1; sign += 2) {
                for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
                    mpfr_rnd_t r = modes[k];
                    int outward = r == MPFR_RNDA || (sign < 0 ? r == MPFR_RNDD :
                        r == MPFR_RNDU || r == MPFR_RNDN);
                    if (sign > 0 && !outward)
                        assert(mpfr_set_ui_2exp(expected, (1UL << 53) - 1,
                            mpfr_get_emax() - 53, MPFR_RNDN) == 0);
                    if (sign < 0 && outward)
                        assert(mpfr_set_si_2exp(expected, -1, mpfr_get_emin() - 1,
                            MPFR_RNDN) == 0);
                    assert(mpfr_set_d(x, sign * 0.5, MPFR_RNDN) == 0);
                    assert(mpfr_set_exp(x, exponents[j]) == 0);
                    mpfr_clear_flags();
                    mpfr_set_erangeflag();
                    int t = mpfr_eint(x, x, r);
                    assert((outward ? sign : -sign) * t > 0);
                    assert((mpfr_signbit(x) != 0) == (sign < 0));
                    if (sign > 0 && outward) assert(mpfr_inf_p(x));
                    else if (sign < 0 && !outward) assert(mpfr_zero_p(x));
                    else assert(mpfr_equal_p(x, expected));
                    mpfr_flags_t range = sign > 0 ? MPFR_FLAGS_OVERFLOW : MPFR_FLAGS_UNDERFLOW;
                    assert(mpfr_flags_save() == (range | MPFR_FLAGS_ERANGE | MPFR_FLAGS_INEXACT));
                }
            }
        }
    }
    mpfr_clears(x, expected, (mpfr_ptr)0);
    mpfr_clear_flags();
    assert(mpfr_set_emin(low) == 0);
    assert(mpfr_set_emax(high) == 0);
}

/* Truncated 53-bit magnitudes and the nearest increment for x=.75*2^e.
 * Generate the table with tools/mpfr_origin.py. The Y1 shift includes -e. */
static void check_origin(void) {
    const struct {
        long e;
        long m[4], shift[4];
        int increment[4];
    } cases[] = {
#include "standalone-origin-vectors.inc"
    };
    const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA};
    mpfr_exp_t low = mpfr_get_emin(), high = mpfr_get_emax();
    assert(mpfr_set_emin(mpfr_get_emin_min()) == 0);
    assert(mpfr_set_emax(mpfr_get_emax_max()) == 0);
    mpfr_t x, expected;
    mpfr_inits2(53, x, expected, (mpfr_ptr)0);
    for (size_t j = 0; j < sizeof cases / sizeof cases[0]; ++j) {
        /* Ei(+x), Y0, Y1, Ei(-x), Y_{-1}, Ai(+x), Ai(-x), all in place. */
        const int columns[] = {0, 1, 2, 0, 2, 3, 3};
        for (size_t op = 0; op < sizeof columns / sizeof columns[0]; ++op) {
            int index = columns[op];
            long sign = op >= 4 ? 1 : -1;
            for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
                mpfr_rnd_t r = modes[k];
                int incr = r == MPFR_RNDN ? cases[j].increment[index] :
                    r == MPFR_RNDA || r == (sign < 0 ? MPFR_RNDD : MPFR_RNDU);
                long m = sign * (cases[j].m[index] + incr);
                assert(mpfr_set_si_2exp(expected, m, cases[j].shift[index], MPFR_RNDN) == 0);
                assert(mpfr_set_d(x, op == 3 || op == 6 ? -0.75 : 0.75, MPFR_RNDN) == 0);
                assert(mpfr_set_exp(x, cases[j].e) == 0);
                mpfr_clear_flags();
                mpfr_set_erangeflag();
                int t = op >= 5 ? mpfr_ai(x, x, r) :
                    op == 4 ? mpfr_yn(x, -1, x, r) :
                    op == 2 ? mpfr_y1(x, x, r) :
                    op == 1 ? mpfr_y0(x, x, r) : mpfr_eint(x, x, r);
                assert(mpfr_equal_p(x, expected));
                assert((incr ? sign : -sign) * t > 0);
                assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_ERANGE));
            }
        }
    }
    /* The 92-bit standalone input has shift emin-1 after stripping zeros. */
    mpfr_t tiny;
    mpfr_init2(tiny, 92);
    assert(mpfr_set_d(tiny, 0.5, MPFR_RNDN) == 0);
    assert(mpfr_set_exp(tiny, mpfr_get_emin()) == 0);
    assert(mpfr_set_emax(-2) == 0);
    mpfr_clear_flags();
    assert(mpfr_ai(x, tiny, MPFR_RNDU) > 0);
    assert(mpfr_inf_p(x) && !mpfr_signbit(x));
    assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_OVERFLOW));
    assert(mpfr_set_emax(mpfr_get_emax_max()) == 0);
    mpfr_clear(tiny);
    /* The very smallest positive input takes Y1 beyond emax. */
    for (size_t k = 0; k < sizeof modes / sizeof modes[0]; ++k) {
        mpfr_rnd_t r = modes[k];
        int outward = r == MPFR_RNDD || r == MPFR_RNDA || r == MPFR_RNDN;
        assert(mpfr_set_d(x, 0.5, MPFR_RNDN) == 0);
        assert(mpfr_set_exp(x, mpfr_get_emin()) == 0);
        mpfr_clear_flags();
        int t = mpfr_y1(x, x, r);
        assert((outward ? -t : t) > 0);
        assert(mpfr_signbit(x) && (mpfr_inf_p(x) != 0) == outward);
        assert(mpfr_flags_save() == (MPFR_FLAGS_INEXACT | MPFR_FLAGS_OVERFLOW));
    }
    assert(mpfr_set_si_2exp(x, -1, -200000, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_y0(x, x, MPFR_RNDN) == 0);
    assert(mpfr_nan_p(x) && mpfr_flags_save() == MPFR_FLAGS_NAN);
    assert(mpfr_set_emax(10) == 0);
    assert(mpfr_set_ui_2exp(x, 1, -200000, MPFR_RNDN) == 0);
    mpfr_clear_flags();
    assert(mpfr_eint(x, x, MPFR_RNDD) < 0);
    assert(mpfr_inf_p(x) && mpfr_signbit(x));
    assert(mpfr_flags_save() == (MPFR_FLAGS_OVERFLOW | MPFR_FLAGS_INEXACT));
    mpfr_clears(x, expected, (mpfr_ptr)0);
    mpfr_clear_flags();
    assert(mpfr_set_emin(low) == 0);
    assert(mpfr_set_emax(high) == 0);
}
#endif

#if defined(MPFR_WANT_FLOAT128) || defined(MPFR_WANT_DECIMAL_FLOATS)
static void check_native_halfway(mpfr_srcptr y, int s, int odd, mpfr_rnd_t r, int t) {
    int away = r == MPFR_RNDA || r == (s < 0 ? MPFR_RNDD : MPFR_RNDU);
    int lo = 2 + odd;
    if (r == MPFR_RNDF) {
        assert(!mpfr_cmp_si_2exp(y, s * lo, -1) ||
               !mpfr_cmp_si_2exp(y, s * (lo + 1), -1));
    } else {
        int up = r == MPFR_RNDN ? odd : away;
        assert((up ? s : -s) * t > 0);
        assert(mpfr_flags_save() == MPFR_FLAGS_INEXACT);
        assert(!mpfr_cmp_si_2exp(y, s * (lo + up), -1));
    }
}
#endif

#ifdef MPFR_WANT_FLOAT128
/* Exact inputs, each (2^bit + delta) * 2^shift. Include both
 * parities and carries into the least normal and infinity. */
static void check_float128(void) {
    assert(mpfr_buildopt_float128_p());
    const _Float128 tiny = __FLT128_DENORM_MIN__;
    const struct {
        int bit, delta, shift;
        _Float128 below, above;
        int nearest_up;
    } cases[] = {
        {0, 0, -16496, 0, tiny, 0}, /* Below the first midpoint. */
        {0, 0, -16495, 0, tiny, 0},
        {1, 1, -16496, 0, tiny, 1}, /* Just above it. */
        {1, 1, -16495, tiny, 2 * tiny, 1},
        {113, -1, -16495, __FLT128_MIN__ - tiny, __FLT128_MIN__, 1},
        {113, 1, -113, 1, 1 + __FLT128_EPSILON__, 0},
        /* Walk the last spacing in quarters, starting at max finite. */
        {115, -4, 16269, __FLT128_MAX__, __FLT128_MAX__, 0},
        {115, -3, 16269, __FLT128_MAX__, __builtin_inff128(), 0},
        {115, -2, 16269, __FLT128_MAX__, __builtin_inff128(), 1},
        {115, -1, 16269, __FLT128_MAX__, __builtin_inff128(), 1},
        /* MPFR 4.2.1 on x86-64 can overflow to infinity even in the
         * inward modes. Require the finite endpoint in those modes. */
        {0, 0, 16384, __FLT128_MAX__, __builtin_inff128(), 1},
        {0, 0, 16385, __FLT128_MAX__, __builtin_inff128(), 1},
        {0, 0, 16386, __FLT128_MAX__, __builtin_inff128(), 1},
    };
    const mpfr_rnd_t modes[] = {
        MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA, MPFR_RNDF
    };
    mpfr_t x, y;
    mpfr_init2(x, 128);
    mpfr_init2(y, 2);
    mpz_t m;
    mpz_init(m);
    for (int s = -1; s <= 1; s += 2) {
        for (unsigned j = 0; j < sizeof modes / sizeof *modes; ++j) {
            mpfr_rnd_t r = modes[j];
            int away = r == MPFR_RNDA || r == (s < 0 ? MPFR_RNDD : MPFR_RNDU);
            for (unsigned i = 0; i < sizeof cases / sizeof *cases; ++i) {
                mpz_set_ui(m, 1);
                mpz_mul_2exp(m, m, cases[i].bit);
                if (cases[i].delta < 0) mpz_sub_ui(m, m, -cases[i].delta);
                if (cases[i].delta > 0) mpz_add_ui(m, m, cases[i].delta);
                if (s < 0) mpz_neg(m, m);
                assert(mpfr_set_z_2exp(x, m, cases[i].shift, MPFR_RNDN) == 0);
                mpfr_clear_flags();
                mpfr_set_divby0();
                _Float128 z = mpfr_get_float128(x, r);
                assert(mpfr_flags_save() == MPFR_FLAGS_DIVBY0);
                assert(!!__builtin_signbit(z) == (s < 0));
                if (r == MPFR_RNDF)
                    assert(s * z == cases[i].below || s * z == cases[i].above);
                else {
                    int up = r == MPFR_RNDN ? cases[i].nearest_up : away;
                    assert(s * z == (up ? cases[i].above : cases[i].below));
                }
            }
            /* Halfway at precision two. Check the ternary result before
             * any conversion back to a native float. */
            for (int odd = 0; odd <= 1; ++odd) {
                mpfr_clear_flags();
                int t = mpfr_set_float128(y, s * (odd ? 1.75F128 : 1.25F128), r);
                check_native_halfway(y, s, odd, r, t);
            }
        }
    }
    mpfr_clear_flags();
    mpz_clear(m);
    mpfr_clears(x, y, (mpfr_ptr)0);
}
#endif

#ifdef MPFR_WANT_DECIMAL_FLOATS
/* Finite inputs to this helper are exactly representable in both formats. */
static int set_decimal(mpfr_ptr x, int bits, _Decimal128 y, mpfr_rnd_t r) {
    return bits == 64 ? mpfr_set_decimal64(x, (_Decimal64)y, r)
                      : mpfr_set_decimal128(x, y, r);
}

/* Widen decimal64 results exactly to share the boundary expectations. */
static _Decimal128 get_decimal(mpfr_srcptr x, int bits, mpfr_rnd_t r, int inexact) {
    mpfr_clear_flags();
    mpfr_set_divby0();
    _Decimal128 y = bits == 64 ? mpfr_get_decimal64(x, r) : mpfr_get_decimal128(x, r);
    assert(mpfr_flags_save() == (MPFR_FLAGS_DIVBY0 | (inexact ? MPFR_FLAGS_INEXACT : 0)));
    if (!mpfr_nan_p(x)) assert(!!__builtin_signbit(y) == !!mpfr_signbit(x));
    return y;
}

static void check_decimal(int bits) {
    assert(mpfr_buildopt_decimal_p());
    int digits = bits == 64 ? 16 : 34;
    int top = bits == 64 ? 369 : 6111;
    _Decimal128 tiny = bits == 64 ? __DEC64_SUBNORMAL_MIN__ : __DEC128_SUBNORMAL_MIN__;
    _Decimal128 max = bits == 64 ? __DEC64_MAX__ : __DEC128_MAX__;
    _Decimal128 inf = __builtin_infd128();
    const mpfr_rnd_t modes[] = {
        MPFR_RNDN, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA, MPFR_RNDF
    };
    mpfr_t x, y;
    mpfr_init2(x, 21000); /* 10^6145 fits in 20414 bits. */
    mpfr_init2(y, 2);
    mpz_t unit, m;
    mpz_inits(unit, m, NULL);
    mpz_ui_pow_ui(unit, 10, top);
    mpfr_clear_flags();
    assert(set_decimal(x, bits, __builtin_nand128(""), MPFR_RNDN) == 0);
    assert(mpfr_nan_p(x) && mpfr_flags_save() == MPFR_FLAGS_NAN);
    _Decimal128 nan = get_decimal(x, bits, MPFR_RNDN, 0);
    assert(nan != nan);
    for (int s = -1; s <= 1; s += 2) {
        for (int i = 0; i < 2; ++i) {
            _Decimal128 z = s * (i ? inf : 0.0DL);
            mpfr_clear_flags();
            assert(set_decimal(x, bits, z, MPFR_RNDN) == 0);
            assert((i ? mpfr_inf_p(x) : mpfr_zero_p(x)) && !!mpfr_signbit(x) == (s < 0));
            assert(mpfr_flags_save() == 0 && get_decimal(x, bits, MPFR_RNDN, 0) == z);
        }
        for (unsigned j = 0; j < sizeof modes / sizeof *modes; ++j) {
            mpfr_rnd_t r = modes[j];
            int away = r == MPFR_RNDA || r == (s < 0 ? MPFR_RNDD : MPFR_RNDU);
            for (int odd = 0; odd <= 1; ++odd) {
                mpfr_clear_flags();
                int t = set_decimal(y, bits, s * (odd ? 1.75DL : 1.25DL), r);
                check_native_halfway(y, s, odd, r, t);
            }

            /* Bracket half a subnormal spacing with adjacent powers of two.
             * Check the flag-preserving MPFR exponent shortcuts too. */
            long k = bits == 64 ? 1323 : 20517;
            long powers[] = {mpfr_get_emin() - 1, -k - 1, -k, mpfr_get_emax() - 1};
            for (int i = 0; i < 4; ++i) {
                assert(mpfr_set_si_2exp(x, s, powers[i], MPFR_RNDN) == 0);
                _Decimal128 z = s * get_decimal(x, bits, r, i == 1 || i == 2);
                _Decimal128 lo = i == 3 ? max : 0, hi = i == 3 ? inf : tiny;
                int up = r == MPFR_RNDN ? i >= 2 : away;
                if (r == MPFR_RNDF) assert(z == lo || z == hi);
                else assert(z == (up ? hi : lo));
            }

            /* From max finite to the next decade in quarter spacings.
             * The exact halfway point rounds to the even carry. */
            for (int i = 0; i < 4; ++i) {
                mpz_ui_pow_ui(m, 10, digits);
                mpz_mul_ui(m, m, 4);
                mpz_sub_ui(m, m, 4 - i);
                mpz_mul(m, m, unit);
                if (s < 0) mpz_neg(m, m);
                assert(mpfr_set_z_2exp(x, m, -2, MPFR_RNDN) == 0);
                _Decimal128 z = s * get_decimal(x, bits, r, i != 0);
                int up = r == MPFR_RNDN ? i >= 2 : i && away;
                if (r == MPFR_RNDF) assert(z == max || (i && z == inf));
                else assert(z == (up ? inf : max));
            }
        }
    }
    mpfr_clear_flags();
    mpz_clears(unit, m, NULL);
    mpfr_clears(x, y, (mpfr_ptr)0);
}
#endif

#ifdef NUMKIT_MPFR_STANDALONE
static void check_variadic_strings(const char *expected, const char *fmt, ...) {
    char buffer[64], *s;
    int n = (int)strlen(expected);
    assert((size_t)n < sizeof(buffer));
    va_list ap;
    va_start(ap, fmt);
    assert(mpfr_vsprintf(buffer, fmt, ap) == n && !strcmp(buffer, expected));
    va_end(ap);
    va_start(ap, fmt);
    assert(mpfr_vsnprintf(NULL, 0, fmt, ap) == n);
    va_end(ap);
    va_start(ap, fmt);
    assert(mpfr_vasprintf(&s, fmt, ap) == n && !strcmp(s, expected));
    va_end(ap);
    mpfr_free_str(s);
}

static void check_radix_strings(void) {
    mpfr_t x;
    mpfr_init2(x, 53);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    /* Default hex aligns the exponent to a nibble. Precision zero
     * instead uses all four high bits, even for a power of two. */
    assert(mpfr_set_ui(x, 1, MPFR_RNDN) == 0);
    check_variadic_strings("0x1p+0|0x8p-3|+0X0001.0P+0|1.p+0",
                           "%Ra|%.0Ra|%+012.1RA|%#Rb", x, x, x, x);
    assert(mpfr_set_d(x, -0.125, MPFR_RNDN) == 0);
    check_variadic_strings("-0x2p-4|-0X8.P-6|-1.000p-3",
                           "%.*Ra|%#.0RA|%.3Rb", -1, x, x, x);
    /* Exactly representable values stay put even when rounding away.
     * At a same-exponent tie choose even, including at precision zero.
     * MPFR 4.2.1 and 4.2.2 instead print 0x9p+0 in these first two cases. */
    assert(mpfr_set_ui(x, 8, MPFR_RNDN) == 0);
    check_variadic_strings("0x8p+0", "%.0RUa", x);
    assert(mpfr_set_d(x, 8.5, MPFR_RNDN) == 0);
    check_variadic_strings("0x8p+0|0X9P+0|1.000p+3",
                           "%.0RNa|%.0R*A|%.3Rb", x, MPFR_RNDA, x, x);
    assert(mpfr_set_d(x, -15.5, MPFR_RNDN) == 0);
    check_variadic_strings("-0x1p+4|-0xfp+0|-0x1p+4",
                           "%.0Ra|%.0RUa|%.0RDa", x, x, x);
    assert(mpfr_set_d(x, 15.96875, MPFR_RNDN) == 0);
    check_variadic_strings("0X1.0P+4|0xf.fp+0|1.0p+4",
                           "%.1RA|%.1RZa|%.1Rb", x, x, x);
    assert(mpfr_set_d(x, -1.5, MPFR_RNDN) == 0);
    check_variadic_strings("-1p+1|-1p+0|-1p+1|-1.1p+0",
                           "%.0Rb|%.0RUb|%.0RDb|%Rb", x, x, x, x);
    mpfr_set_zero(x, -1);
    check_variadic_strings("-0x0p+0|-0X0.00P+0|-0.p+0", "%Ra|%.2RA|%#Rb", x, x, x);
    mpfr_set_inf(x, 1);
    check_variadic_strings(" +INF|inf", "%+05RA|%Rb", x, x);
    assert(mpfr_set_ui_2exp(x, 7, -1000000000, MPFR_RNDN) == 0);
    check_variadic_strings("0x7p-1000000000|1.11p-999999998", "%Ra|%Rb", x, x);
    assert(mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    mpfr_clear_flags();
    mpfr_clear(x);
}

static void check_significant_strings(void) {
    mpfr_t x;
    mpfr_init2(x, 24);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    /* A carry can cross either boundary of the fixed notation range. */
    assert(mpfr_set_d(x, 999.5, MPFR_RNDN) == 0);
    check_variadic_strings("1e+03|999|1.00E+03", "%.3Rg|%.3RDg|%#.3RG", x, x, x);
    assert(mpfr_set_ui_2exp(x, 13, -17, MPFR_RNDN) == 0);
    check_variadic_strings("0.0001|9e-05|0.0001", "%.0Rg|%.1RDg|%.1RUg", x, x, x);
    assert(mpfr_set_ui(x, 85, MPFR_RNDN) == 0);
    check_variadic_strings("8e+01|9e+01", "%.0Re|%.0RUe", x, x);
    assert(mpfr_set_ui(x, 95, MPFR_RNDN) == 0);
    check_variadic_strings("1E+02|9E+01", "%.0RE|%.0RDG", x, x);
    mpfr_set_zero(x, -1);
    check_variadic_strings("-0.00000000e+00|-0.00000000E+00|-0.00",
                           "%Re|%.*RE|%#.3RG", x, -1, x, x);
    assert(mpfr_set_ui_2exp(x, 1, -1000000, MPFR_RNDN) == 0);
    check_variadic_strings("1.01e-301030|1.010034e-301030", "%.2Re|%.7Rg", x, x);
    assert(mpfr_set_ui_2exp(x, 1, 1000000, MPFR_RNDN) == 0);
    check_variadic_strings("9.90e+301029|9.900656e+301029", "%.2Re|%.7Rg", x, x);
    assert(mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    mpfr_clear_flags();
    mpfr_clear(x);
}

static void check_fixed_strings(void) {
    mpfr_t x;
    mpfr_init2(x, 53);
    assert(mpfr_set_d(x, -3.25, MPFR_RNDN) == 0);
    const char *fmt = "[%+07.*R*f] %% %.1RNf";
    const char expected[] = "[-0003.3] % -3.2";
    const int n = sizeof(expected) - 1;
    char buf[sizeof(expected) + 4], *s;
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    check_variadic_strings(expected, fmt, 1, MPFR_RNDD, x, x);
    assert(mpfr_sprintf(buf, fmt, 1, MPFR_RNDD, x, x) == n);
    assert(!strcmp(buf, expected));
    assert(mpfr_asprintf(&s, fmt, 1, MPFR_RNDD, x, x) == n && !strcmp(s, expected));
    mpfr_free_str(s);
    assert(mpfr_snprintf(NULL, 0, fmt, 1, MPFR_RNDD, x, x) == n);
    for (size_t size = 0; size <= sizeof(expected) + 1; size++) {
        memset(buf, '!', sizeof(buf));
        assert(mpfr_snprintf(buf + 1, size, fmt, 1, MPFR_RNDD, x, x) == n);
        assert(buf[0] == '!');
        size_t written = size < sizeof(expected) ? size : sizeof(expected);
        if (written) {
            assert(!memcmp(buf + 1, expected, written - 1));
            assert(buf[written] == '\0');
        }
        for (size_t j = written + 1; j < sizeof(buf); j++) assert(buf[j] == '!');
    }
    check_variadic_strings("", "");
    assert(mpfr_asprintf(&s, "") == 0 && s[0] == '\0');
    mpfr_free_str(s);
    assert(mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    mpfr_clear_flags();
    mpfr_clear(x);
}

static void check_fixed_print(void) {
    FILE *file = tmpfile();
    assert(file);
    mpfr_t x, y;
    mpfr_inits2(137, x, y, (mpfr_ptr)0);
    mpfr_set_d(x, -2.5, MPFR_RNDN);
    mpfr_set_d(y, 3.25, MPFR_RNDN);
    mpfr_clear_flags();
    mpfr_set_erangeflag();
    /* Nearest ties, negative dynamic width, alternate radix point,
     * zero padding and multiple fields in a single call. */
    const char expected[] = "-2.  |+003.3|%|-3|3.2\n";
    int n = mpfr_fprintf(file, "%#*.0RNf|%+06.*R*f|%%|%.RYf|%.1RZf\n",
                         -5, x, 1, MPFR_RNDU, y, x, y);
    assert(n == (int)sizeof(expected) - 1);
    assert(mpfr_flags_save() == MPFR_FLAGS_ERANGE);
    mpfr_set_zero(x, -1);
    mpfr_set_inf(y, 1);
    assert(mpfr_fprintf(file, "%Rf|%+08RF\n", x, y) == 19);
    mpfr_set_nan(x);
    mpfr_setsign(x, x, 0, MPFR_RNDN);
    mpfr_set_si_2exp(y, -1, mpfr_get_emin() - 1, MPFR_RNDN);
    mpfr_clear_flags();
    assert(mpfr_fprintf(file, "%RF|%.2RDf|%.2RUf\n", x, y, y) == 16);
    assert(!mpfr_flags_save());
    rewind(file);
    char line[64];
    assert(fgets(line, sizeof(line), file) && !strcmp(line, expected));
    assert(fgets(line, sizeof(line), file) && !strcmp(line, "-0.000000|    +INF\n"));
    assert(fgets(line, sizeof(line), file) && !strcmp(line, "NAN|-0.01|-0.00\n"));
    assert(fgetc(file) == EOF && feof(file));
    assert(fclose(file) == 0);
    mpfr_clears(x, y, (mpfr_ptr)0);
}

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
#ifdef NUMKIT_MPFR_STANDALONE
    check_large_li2();
    check_large_ei();
    check_origin();
#endif
#ifdef MPFR_WANT_DECIMAL_FLOATS
    check_decimal(64);
    check_decimal(128);
#elif defined(NUMKIT_MPFR_STANDALONE)
    assert(!mpfr_buildopt_decimal_p());
#endif
#ifdef MPFR_WANT_FLOAT128
    check_float128();
#elif defined(NUMKIT_MPFR_STANDALONE)
    assert(!mpfr_buildopt_float128_p());
#endif
    check_sparse_sum();
    trig_ranges();
    check_hyperbolic();
#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_BETA)
    check_beta();
#endif
    power_limits();
    check_scaled_arithmetic();
    check_rounding_range();
    check_logs();
#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_GAMMA_INC)
    check_gamma_inc();
#endif
    check_rationals();
#if defined(NUMKIT_MPFR_STANDALONE) || defined(NUMKIT_TEST_FPIF)
    check_fpif();
#endif
    check_tiny();
#ifdef NUMKIT_MPFR_STANDALONE
    check_radix_strings();
    check_significant_strings();
    check_fixed_strings();
    check_fixed_print();
    check_erandom();
    check_nrandom();
    check_grandom();
#endif
    mpfr_t a, b, c, v;
    mpfr_inits2(53, a, b, c, v, (mpfr_ptr)0);
    exponent_limits(a, b, v);
    get_flt_cases();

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
