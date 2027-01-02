/* Private GNU ld --wrap adapter. Compile once for FLINT and once for
 * its test drivers. Hidden symbols keep the two sources distinguishable.
 * Only undefined references at those link sites are redirected. */
#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>
#include "trace.h"

_Static_assert(GMP_NUMB_BITS == 64 && sizeof(long) == 8 && GMP_NAIL_BITS == 0,
               "requires 64-bit GMP limbs on LP64");
typedef struct { const uint64_t *words; int size; } input;
typedef struct { input num, den; } fraction;
typedef void (*writer)(void *, const uint64_t *, size_t, bool);

extern void nk_integer(uint8_t, void *, input, input, writer);
extern void nk_rational(uint8_t, void *, void *, fraction, fraction, writer);

static input view(mpz_srcptr x) {
    return (input){x->_mp_d, x->_mp_size};
}

static void store(void *out, const uint64_t *words, size_t n, bool negative) {
    mpz_ptr x = out;
    if (!n) {
        mpz_set_ui(x, 0);
        return;
    }
    mpz_import(x, n, -1, sizeof(*words), 0, 0, words);
    if (negative) mpz_neg(x, x);
}

static void integer(mpz_ptr out, input a, input b, char op) {
    TRACE(ORIGIN ".z_enter");
    nk_integer(op, out, a, b, store);
    TRACE(ORIGIN ".integer");
}

#define BINARY(name, op) \
    void __wrap___gmpz_##name(mpz_ptr out, mpz_srcptr a, mpz_srcptr b) { \
        integer(out, view(a), view(b), op); \
    }
BINARY(add, '+')
BINARY(sub, '-')
BINARY(mul, '*')
BINARY(divexact, 't')

#define WORD(name, op) \
    void __wrap___gmpz_##name##_ui(mpz_ptr out, mpz_srcptr a, unsigned long b) { \
        integer(out, view(a), (input){&b, b != 0}, op); \
    }
WORD(add, '+')
WORD(sub, '-')
WORD(mul, '*')
WORD(divexact, 't')

void __wrap___gmpz_ui_sub(mpz_ptr out, unsigned long a, mpz_srcptr b) {
    integer(out, (input){&a, a != 0}, view(b), '-');
}
void __wrap___gmpz_mul_si(mpz_ptr out, mpz_srcptr a, long b) {
    uint64_t mag = b < 0 ? 0UL - (unsigned long)b : (unsigned long)b;
    integer(out, view(a), (input){&mag, (b > 0) - (b < 0)}, '*');
}

static void accumulate(mpz_ptr out, mpz_srcptr a, input b, char op) {
    mpz_t product;
    mpz_init(product);
    integer(product, view(a), b, '*');
    integer(out, view(out), view(product), op);
    mpz_clear(product);
}
#define ACCUMULATE(name, op) \
    void __wrap___gmpz_##name(mpz_ptr out, mpz_srcptr a, mpz_srcptr b) { \
        accumulate(out, a, view(b), op); \
    } \
    void __wrap___gmpz_##name##_ui(mpz_ptr out, mpz_srcptr a, unsigned long b) { \
        accumulate(out, a, (input){&b, b != 0}, op); \
    }
ACCUMULATE(addmul, '+')
ACCUMULATE(submul, '-')

/* Keep q separate until r = a - q*b is complete. GMP allows outputs
 * to alias either input, including a crossed pair. */
static void divide(mpz_ptr q, mpz_ptr r, mpz_srcptr a, mpz_srcptr b, char op) {
    if (!r) {
        integer(q, view(a), view(b), op);
        return;
    }
    mpz_t quotient, product;
    mpz_inits(quotient, product, NULL);
    integer(quotient, view(a), view(b), op);
    integer(product, view(quotient), view(b), '*');
    size_t width = mpz_size(b);
    integer(r, view(a), view(product), '-');
    /* FLINT 2.9's mulmod_preinv tests pass reduced mpz operands to mpn
     * at the divisor's width. mpz_import only copies significant words.
     * Clear padding within the existing allocation so an in-place
     * reduction cannot leave old dividend words in those operands. */
    if (r->_mp_alloc > 0) {
        if (width > (size_t)r->_mp_alloc) width = (size_t)r->_mp_alloc;
        for (size_t i = mpz_size(r); i < width; ++i) r->_mp_d[i] = 0;
    }
    if (q) mpz_set(q, quotient);
    mpz_clears(quotient, product, NULL);
}
#define DIVIDE(name, op) \
    void __wrap___gmpz_##name##_q(mpz_ptr q, mpz_srcptr a, mpz_srcptr b) { \
        divide(q, NULL, a, b, op); \
    } \
    void __wrap___gmpz_##name##_r(mpz_ptr r, mpz_srcptr a, mpz_srcptr b) { \
        divide(NULL, r, a, b, op); \
    } \
    void __wrap___gmpz_##name##_qr(mpz_ptr q, mpz_ptr r, mpz_srcptr a, mpz_srcptr b) { \
        divide(q, r, a, b, op); \
    }
DIVIDE(tdiv, 't')
DIVIDE(fdiv, 'f')
DIVIDE(cdiv, 'c')

void __wrap___gmpz_mod(mpz_ptr r, mpz_srcptr a, mpz_srcptr b) {
    divide(NULL, r, a, b, mpz_sgn(b) < 0 ? 'c' : 'f');
}

static fraction ratio(mpq_srcptr q) {
    return (fraction){view(mpq_numref(q)), view(mpq_denref(q))};
}
#define RATIONAL(name, op) \
    void __wrap___gmpq_##name(mpq_ptr out, mpq_srcptr a, mpq_srcptr b) { \
        TRACE(ORIGIN ".q_enter"); \
        nk_rational(op, mpq_numref(out), mpq_denref(out), ratio(a), ratio(b), store); \
        TRACE(ORIGIN ".rational"); \
    }
RATIONAL(add, '+')
RATIONAL(sub, '-')
RATIONAL(mul, '*')
RATIONAL(div, '/')

void __wrap___gmpq_canonicalize(mpq_ptr x) {
    nk_rational('=', mpq_numref(x), mpq_denref(x), ratio(x), ratio(x), store);
    TRACE(ORIGIN ".reduce");
}

extern uint64_t nk_limbs(uint8_t, mp_ptr, mp_srcptr, mp_srcptr, size_t, uint64_t);
static mp_limb_t limbs(char op, mp_ptr out, mp_srcptr a, mp_srcptr b,
                       mp_size_t n, mp_limb_t word) {
    if (n <= 0) abort();
    TRACE(ORIGIN ".n_enter");
    mp_limb_t carry = nk_limbs(op, out, a, b, (size_t)n, word);
    TRACE(ORIGIN ".limbs");
    return carry;
}
#define PAIR(name, op) \
    mp_limb_t __wrap___gmpn_##name(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n) { \
        return limbs(op, r, a, b, n, 0); \
    }
PAIR(add_n, '+')
PAIR(sub_n, '-')
#define SCALAR(name, op) \
    mp_limb_t __wrap___gmpn_##name(mp_ptr r, mp_srcptr a, mp_size_t n, mp_limb_t v) { \
        return limbs(op, r, a, NULL, n, v); \
    }
SCALAR(mul_1, '*')
SCALAR(addmul_1, 'a')
SCALAR(submul_1, 's')
