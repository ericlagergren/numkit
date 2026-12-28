#include "mpfr.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* At three bits the two midpoints below have opposite even neighbors. */
static void halfway(void) {
    mpfr_t x;
    mpfr_init2(x, 3);
    assert(mpfr_set_d(x, 1.125, MPFR_RNDN) < 0);
    assert(mpfr_get_d(x, MPFR_RNDN) == 1);
    assert(mpfr_set_d(x, 1.375, MPFR_RNDN) > 0);
    assert(mpfr_get_d(x, MPFR_RNDN) == 1.5);
    assert(mpfr_set_d(x, -1.125, MPFR_RNDD) < 0);
    assert(mpfr_get_d(x, MPFR_RNDN) == -1.25);
    assert(mpfr_set_d(x, -1.125, MPFR_RNDU) > 0);
    assert(mpfr_get_d(x, MPFR_RNDN) == -1);
    mpfr_clear(x);
}

/* A finite adapter value can overflow a double in either direction. */
static void double_overflow(void) {
    mpfr_t x;
    mpfr_init2(x, DBL_MANT_DIG);
    assert(!mpfr_set_d(x, DBL_MAX, MPFR_RNDN));
    assert(mpfr_get_d(x, MPFR_RNDN) == DBL_MAX);
    assert(!mpfr_add(x, x, x, MPFR_RNDN));
    assert(mpfr_number_p(x));
    assert(mpfr_get_d(x, MPFR_RNDZ) == DBL_MAX);
    assert(mpfr_get_d(x, MPFR_RNDD) == DBL_MAX);
    assert(mpfr_get_d(x, MPFR_RNDU) == INFINITY);
    assert(mpfr_get_d(x, MPFR_RNDN) == INFINITY);
    assert(!mpfr_neg(x, x, MPFR_RNDN));
    assert(mpfr_get_d(x, MPFR_RNDU) == -DBL_MAX);
    assert(mpfr_get_d(x, MPFR_RNDD) == -INFINITY);
    mpfr_clear(x);
}

/* MPFI exchanges endpoints and FLINT supplies exact GMP fractions. */
static void consumers(void) {
    mpfr_t x, y;
    mpq_t in, out;
    mpq_init(in);
    mpq_init(out);
    mpq_set_ui(in, 1, 3);
    mpfr_init2(x, 3);
    assert(mpfr_set_q(x, in, MPFR_RNDD) < 0);
    mpfr_get_q(out, x);
    assert(mpq_cmp_ui(out, 5, 16) == 0);
    assert(!mpfr_init_set(y, x, MPFR_RNDN));
    assert(mpfr_set_q(x, in, MPFR_RNDU) > 0);
    mpfr_swap(x, y);
    assert(mpfr_get_prec(y) == 3 && mpfr_get_prec(x) == 53);
    mpfr_get_q(out, y);
    assert(mpq_cmp_ui(out, 3, 8) == 0);
    mpfr_clear_nanflag();
    assert(!mpfr_nanflag_p());
    mpfr_set_nan(y);
    assert(mpfr_nan_p(y) && mpfr_nanflag_p());
    mpfr_clear_nanflag();
    mpfr_clear(x);
    mpfr_clear(y);
    mpq_clear(in);
    mpq_clear(out);
}

int main(void) {
    consumers();
    halfway();
    double_overflow();

    /* Replace either operand, both operands and a value by itself. */
    mpfr_t x, y;
    mpfr_init2(x, 113);
    mpfr_init2(y, 113);
    assert(mpfr_nan_p(x));
    assert(!mpfr_strtofr(x, "-1.25", NULL, 10, MPFR_RNDN));
    assert(!mpfr_set_d(y, 2, MPFR_RNDN));
    assert(!mpfr_mul(x, x, y, MPFR_RNDN));
    assert(mpfr_get_d(x, MPFR_RNDN) == -2.5);
    assert(!mpfr_div(y, x, y, MPFR_RNDN));
    assert(mpfr_get_d(y, MPFR_RNDN) == -1.25);
    assert(!mpfr_neg(y, y, MPFR_RNDN));
    assert(!mpfr_add(y, y, y, MPFR_RNDN));
    assert(!mpfr_add(x, x, y, MPFR_RNDN) && mpfr_zero_p(x));
    assert(!mpfr_set_d(x, -0.0, MPFR_RNDN) && mpfr_signbit(x));
    assert(!mpfr_set(x, x, MPFR_RNDN));
    mpfr_set_prec(x, 53);
    assert(mpfr_nan_p(x));
    mpfr_sqrt(y, y, MPFR_RNDN);
    char buf[16];
    assert(mpfr_snprintf(buf, sizeof buf, "%*.*R*g", 0, 7, MPFR_RNDN, y) == 8);
    assert(strcmp(buf, "1.581139") == 0);
    mpfr_clear(x);
    mpfr_clear(y);
}
