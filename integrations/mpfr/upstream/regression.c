/* Exercise the same cases against stock MPFR and the private adapter. */
#include <assert.h>
#include <stdio.h>
#include <mpfr.h>

int main(void) {
    mpfr_t a, b, c, v;
    mpfr_inits2(53, a, b, c, v, (mpfr_ptr)0);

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
