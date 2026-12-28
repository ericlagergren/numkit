/* Link these same translation units once with MPFR and once with numkit.
 * A decimal rendering or a conversion to double can hide low-bit errors. */
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <mpfr.h>
#include <mpc.h>
#include <mpfi.h>
#include <fmpq.h>

static void emit(mpfr_srcptr value) {
    if (!mpfr_number_p(value))
        abort();
    mpq_t exact;
    mpq_init(exact);
    mpfr_get_q(exact, value);
    gmp_printf(" %d:%Qd", !!mpfr_signbit(value), exact);
    mpq_clear(exact);
}

static void complex_result(int status, mpc_srcptr z) {
    printf("mpc %d", status);
    emit(mpc_realref(z));
    emit(mpc_imagref(z));
    putchar('\n');
}

static void interval_result(int status, mpfi_srcptr z) {
    printf("mpfi %d", status);
    emit(&z->left);
    emit(&z->right);
    putchar('\n');
}

static void intervals(long bits, long i) {
    mpfi_t a, b, c;
    mpfi_init2(a, 80);
    mpfi_init2(b, 80);
    mpfi_init2(c, bits);
    mpfr_set_si(&a->left, i, MPFR_RNDN);
    mpfr_set_si(&a->right, i + 5, MPFR_RNDN);
    mpfr_set_si(&b->left, 19 - i, MPFR_RNDN);
    mpfr_set_si(&b->right, 100003, MPFR_RNDN);
    interval_result(mpfi_add(c, a, b), c);
    interval_result(mpfi_sub(c, a, b), c);
    interval_result(mpfi_mul(c, a, b), c);
    interval_result(mpfi_sqrt(c, b), c);
    interval_result(mpfi_neg(c, c), c);
    mpfi_clear(c);
    mpfi_clear(b);
    mpfi_clear(a);
}

static void complex_ops(long bits, long i, mpfr_rnd_t re, mpfr_rnd_t im) {
    mpc_t a, b, c;
    mpc_init2(a, 80);
    mpc_init2(b, 80);
    mpc_init2(c, bits);
    mpc_rnd_t mode = MPC_RND(re, im);
    mpfr_set_si(mpc_realref(a), 123456789 + i, MPFR_RNDN);
    mpfr_set_si(mpc_imagref(a), i - 123456789, MPFR_RNDN);
    mpfr_set_d(mpc_realref(b), 0x1p-45, MPFR_RNDN);
    mpfr_set_d(mpc_imagref(b), -0x1p-45, MPFR_RNDN);
    complex_result(mpc_add(c, a, b, mode), c);
    complex_result(mpc_sub(c, a, b, mode), c);
    complex_result(mpc_conj(c, a, mode), c);
    complex_result(mpc_neg(c, c, mode), c);
    mpc_clear(c);
    mpc_clear(b);
    mpc_clear(a);
}

/* FLINT's small fmpz representation is the signed word itself. Use only
 * reduced, inline operands so no prebuilt libflint enters either process. */
static void conversions(long bits, long i, mpfr_rnd_t mode) {
    mpfr_t x;
    mpfr_init2(x, bits);
    fmpq_t q;
    *fmpq_numref(q) = i;
    *fmpq_denref(q) = i ? 37 : 1;
    int t = fmpq_get_mpfr(x, q, mode);
    printf("flint %d", (t > 0) - (t < 0));
    emit(x);
    putchar('\n');
    fmpz_t n = {i * 123456789};
    fmpz_get_mpfr(x, n, mode);
    printf("flint");
    emit(x);
    putchar('\n');
    mpfr_clear(x);
}

int main(void) {
    const long precision[] = {8, 24, 53, 113};
    const mpfr_rnd_t mode[] = {MPFR_RNDN, MPFR_RNDD, MPFR_RNDU, MPFR_RNDZ, MPFR_RNDA};
    for (int p = 0; p < 4; ++p) {
        for (long i = -16; i <= 16; ++i) {
            intervals(precision[p], i);
            for (int m = 0; m < 5; ++m) {
                complex_ops(precision[p], i, mode[m], mode[(m + 1) % 5]);
                conversions(precision[p], i, mode[m]);
            }
        }
    }
}
