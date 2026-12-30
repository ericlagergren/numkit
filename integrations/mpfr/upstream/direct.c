/* Compile twice. Only the reference executable can use MPFR. Both take
 * exact dyadic inputs and print results at the requested decimal precision. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef REFERENCE
#include <mpfr.h>
#define NAMED(name, ref) {#name, mpfr_##ref}
typedef int (*operation)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
static const mpfr_rnd_t modes[] = {MPFR_RNDN, MPFR_RNDD, MPFR_RNDU, MPFR_RNDZ, MPFR_RNDA};

static void evaluate(operation op, const char *input, unsigned digits, unsigned mode) {
    mpfr_t x, lo, hi;
    mpfr_inits2(512, x, lo, hi, (mpfr_ptr)0);
    char *end;
    if (mpfr_strtofr(x, input, &end, 10, MPFR_RNDN) || *end) abort();
    op(lo, x, MPFR_RNDD);
    op(hi, x, MPFR_RNDU);
    if (!mpfr_number_p(lo) || !mpfr_number_p(hi)) abort();
    /* The entire enclosure must round to the same decimal. */
    mpfr_exp_t e, f;
    char *a = mpfr_get_str(NULL, &e, 10, digits, lo, modes[mode]);
    char *b = mpfr_get_str(NULL, &f, 10, digits, hi, modes[mode]);
    if (e != f || strcmp(a, b)) {
        fprintf(stderr, "Inconclusive reference for %s: %s vs %s\n", input, a, b);
        exit(1);
    }
    printf("%se%ld\n", a, (long)e - digits);
    mpfr_free_str(a);
    mpfr_free_str(b);
    mpfr_clears(x, lo, hi, (mpfr_ptr)0);
}
#else
#include <numkit.h>
#define NAMED(name, ref) {#name, numkit_decimal_##name}
typedef numkit_decimal_result (*operation)(const numkit_decimal *, uint32_t, int32_t);
static const int32_t modes[] = {
    NUMKIT_ROUNDING_HALF_EVEN, NUMKIT_ROUNDING_FLOOR, NUMKIT_ROUNDING_CEILING,
    NUMKIT_ROUNDING_DOWN, NUMKIT_ROUNDING_UP
};

static void evaluate(operation op, const char *input, unsigned digits, unsigned mode) {
    numkit_decimal_result x = numkit_decimal_parse(input, strlen(input));
    if (x.flags) abort();
    numkit_decimal_result y = op(x.value, digits, modes[mode]);
    if (y.flags & ~(NUMKIT_STATUS_ROUNDED | NUMKIT_STATUS_INEXACT)) {
        fprintf(stderr, "Unexpected status for %s: %u\n", input, y.flags);
        exit(1);
    }
    char text[128];
    size_t n = numkit_decimal_format(y.value, text, sizeof text);
    if (!n || n >= sizeof text) abort();
    printf("%.*s\n", (int)n, text);
    numkit_decimal_free(y.value);
    numkit_decimal_free(x.value);
}
#endif

/* Keep a fixed degree, order or full turn for the multi-argument
 * functions so both executables can use the same unary test loop. */
#ifdef REFERENCE
#define FIXED(name, param, expression) \
    static int check_##name(mpfr_ptr y, mpfr_srcptr x, mpfr_rnd_t r) { return expression; }
#else
#define FIXED(name, param, expression) \
    static numkit_decimal_result check_##name(const numkit_decimal *x, uint32_t p, int32_t r) { \
        return numkit_decimal_##name(x, param, p, r); \
    }
#endif
FIXED(sin_u, 360, mpfr_sinu(y, x, 360, r))
FIXED(cos_u, 360, mpfr_cosu(y, x, 360, r))
FIXED(tan_u, 360, mpfr_tanu(y, x, 360, r))
FIXED(asin_u, 360, mpfr_asinu(y, x, 360, r))
FIXED(acos_u, 360, mpfr_acosu(y, x, 360, r))
FIXED(atan_u, 360, mpfr_atanu(y, x, 360, r))
FIXED(bessel_j, 3, mpfr_jn(y, 3, x, r))
FIXED(bessel_y, 3, mpfr_yn(y, 3, x, r))
FIXED(nth_root, 3, mpfr_rootn_ui(y, x, 3, r))
FIXED(recip_nth_root, 2, mpfr_rec_sqrt(y, x, r))
FIXED(compound, 3, mpfr_compound_si(y, x, 3, r))

#define CHECK(name) {#name, check_##name}
#define OP(name) NAMED(name, name)
#define COUNT(a) (sizeof(a) / sizeof((a)[0]))
int main(void) {
#ifdef REFERENCE
    /* Compare large reflected zeta values before binary range clipping. */
    if (mpfr_set_emax(mpfr_get_emax_max())) abort();
#endif
    static const struct { const char *name; operation op; } cases[] = {
        OP(gamma), OP(zeta), OP(log1p), OP(expm1), OP(atan), OP(tan),
        OP(sinh), OP(cosh), OP(tanh), OP(asinh), OP(acosh), OP(atanh),
        OP(log2p1), OP(log10p1), OP(exp2m1), OP(exp10m1), OP(erf), OP(erfc),
        OP(digamma), NAMED(airy_ai, ai), NAMED(ei, eint), NAMED(dilog, li2),
        CHECK(sin_u), CHECK(cos_u), CHECK(tan_u), CHECK(asin_u), CHECK(acos_u),
        CHECK(atan_u), CHECK(bessel_j), CHECK(bessel_y), CHECK(nth_root),
        CHECK(recip_nth_root), CHECK(compound)
    };
    static const unsigned prec[] = {7, 16, 34};
    static const char *const values[] = {
        "-0.875", "-0.25", "0.0009765625", "0.375", "0.5", "0.9990234375",
        "1.0009765625", "1.5", "2.25", "7.75",
        "-1025", "-1027", "-400000001", "-400000003"
    };
    for (size_t i = 0; i < COUNT(cases); i++) {
        const char *name = cases[i].name;
        for (size_t j = 0; j < COUNT(values); j++) {
            const char *v = values[j];
            double x = strtod(v, NULL);
            /* Only zeta needs the large negative integer cases. */
            if (x < -1 && strcmp(name, "zeta")) continue;
            /* Restrict to common finite domains. */
            if (x < 1 && !strcmp(name, "acosh")) continue;
            if (x > 1 && (!strcmp(name, "atanh") || !strcmp(name, "asin_u") ||
                          !strcmp(name, "acos_u"))) continue;
            if (x < 0 && (!strcmp(name, "bessel_y") || !strcmp(name, "recip_nth_root")))
                continue;
            for (size_t k = 0; k < COUNT(prec); k++) {
                for (unsigned m = 0; m < COUNT(modes); m++) {
                    printf("%s %s %u %c ", name, v, prec[k], "NDUZA"[m]);
                    evaluate(cases[i].op, v, prec[k], m);
                }
            }
        }
    }
}
