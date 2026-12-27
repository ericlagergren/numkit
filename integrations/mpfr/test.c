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

int main(void) {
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
