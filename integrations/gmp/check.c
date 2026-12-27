/* Compile twice and compare the entire transcript against stock GMP.
 * Keep the random generator and output routines outside the wrapped set. */
#include <gmp.h>
#include <limits.h>
#include <stdio.h>

static void print_z(mpz_srcptr z) {
    gmp_printf("%Zx\n", z);
}

static void print_words(mp_srcptr a, int n, mp_limb_t carry) {
    printf("%lx:", carry);
    for (int i = 0; i < n; ++i) printf("%016lx", a[i]);
    putchar('\n');
}

int main(void) {
    gmp_randstate_t random;
    gmp_randinit_default(random);
    gmp_randseed_ui(random, 291);
    mpz_t x, y, r, s;
    mpz_inits(x, y, r, s, NULL);
#ifdef CHECK_FLINT_PADDING
    /* FLINT's mulmod_preinv drivers read the reduced operand at the
     * divisor's width, even when the remainder has fewer limbs. This
     * extra guarantee is specific to the adapter, outside GMP's API. */
    mpz_setbit(y, 151);
    for (unsigned long low = 0; low <= 1; ++low) {
        mpz_set(x, y);
        mpz_add_ui(x, x, low);
        mpz_fdiv_r(x, x, y);
        if (mpz_cmp_ui(x, low) || x->_mp_alloc < 3 ||
            x->_mp_d[0] != low || x->_mp_d[1] || x->_mp_d[2]) return 1;
    }
#endif
    mpq_t a, b, c;
    mpq_inits(a, b, c, NULL);
    const int bits[] = {1, 63, 64, 128, 192, 254, 255, 256, 257, 384, 1024, 2048};
    for (unsigned i = 0; i < sizeof bits / sizeof *bits; ++i) {
        for (int j = 0; j < 16; ++j) {
            mpz_rrandomb(x, random, bits[i]);
            mpz_rrandomb(y, random, bits[i] / 2 + 1);
            if (j == 0) mpz_set_ui(x, 0);
            if (j == 1) mpz_setbit(x, 255);
            if (j & 1) mpz_neg(x, x);
            if (j & 2) mpz_neg(y, y);
            mpz_add(r, x, y); print_z(r);
            mpz_sub(r, x, y); print_z(r);
            mpz_mul(r, x, y); print_z(r);
            mpz_divexact(r, r, y); print_z(r);
            mpz_add_ui(r, x, ULONG_MAX); print_z(r);
            mpz_sub_ui(r, x, ULONG_MAX); print_z(r);
            mpz_ui_sub(r, ULONG_MAX, x); print_z(r);
            mpz_mul_si(r, x, LONG_MIN); print_z(r);
            mpz_mul_ui(r, x, ULONG_MAX); print_z(r);
            mpz_divexact_ui(r, r, ULONG_MAX); print_z(r);
            mpz_addmul(r, r, y); print_z(r);
            mpz_submul(r, x, r); print_z(r);
            mpz_addmul_ui(r, r, 87); print_z(r);
            mpz_submul_ui(r, r, 7); print_z(r);
            mpz_mod(r, x, y); print_z(r);
#define CHECK_DIV(name) do { \
    mpz_##name##_q(r, x, y); print_z(r); \
    mpz_##name##_r(r, x, y); print_z(r); \
    mpz_set(r, x); mpz_set(s, y); \
    mpz_##name##_qr(s, r, r, s); print_z(s); print_z(r); \
} while (0)
            CHECK_DIV(fdiv);
            CHECK_DIV(tdiv);
            CHECK_DIV(cdiv);
            mpq_set_num(a, x);
            mpq_set_den(a, y);
            mpq_canonicalize(a);
            mpq_set_z(b, y);
            mpq_add(c, a, b); gmp_printf("%Qx\n", c);
            mpq_sub(c, c, b); gmp_printf("%Qx\n", c);
            mpq_mul(c, c, a); gmp_printf("%Qx\n", c);
            mpq_div(b, c, b); gmp_printf("%Qx\n", b);

            mp_limb_t u[16], v[16];
            int n = j + 1;
            for (int k = 0; k < n; ++k) {
                u[k] = gmp_urandomb_ui(random, 64);
                v[k] = gmp_urandomb_ui(random, 64);
            }
            mp_limb_t carry = mpn_add_n(u, u, v, n);
            print_words(u, n, carry);
            carry = mpn_sub_n(u, v, u, n); print_words(u, n, carry);
            carry = mpn_mul_1(u, u, n, ULONG_MAX); print_words(u, n, carry);
            carry = mpn_addmul_1(u, v, n, ULONG_MAX); print_words(u, n, carry);
            carry = mpn_submul_1(u, v, n, 37); print_words(u, n, carry);
        }
    }
    mpq_clears(a, b, c, NULL);
    mpz_clears(x, y, r, s, NULL);
    gmp_randclear(random);
    return 0;
}
