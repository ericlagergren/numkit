/* Private IEEE binary128 conversions for the standalone test objects.
 * A normal finite magnitude has a 113-bit significand. The subnormal
 * lattice has fixed step 2^-16494. Keep the exponent separate throughout. */
typedef unsigned __int128 quad_word;
static const quad_word quad_unit = (quad_word)1 << 112;
static const quad_word quad_inf = (quad_word)32767 << 112;

int mpfr_set_float128(mpfr_ptr x, _Float128 value, mpfr_rnd_t r) {
    quad_word raw;
    memcpy(&raw, &value, sizeof raw);
    int sign = raw >> 127 ? -1 : 1;
    int exponent = (raw >> 112) & 32767;
    quad_word m = raw & (quad_unit - 1);
    if (exponent == 32767) {
        if (m) mpfr_set_nan(x);
        else mpfr_set_inf(x, sign);
        return 0;
    }
    if (exponent) m |= quad_unit;
    mpz_t coefficient;
    mpz_init(coefficient);
    mpz_import(coefficient, 1, 1, sizeof m, 0, 0, &m);
    int t = store_integer(x, coefficient, (exponent ? exponent : 1) - 16383 - 112, sign, r);
    mpz_clear(coefficient);
    return t;
}

static quad_word quad_magnitude(mpfr_srcptr x, mpfr_rnd_t r) {
    if (mpfr_nan_p(x)) return quad_inf | (quad_unit >> 1);
    if (mpfr_inf_p(x)) return quad_inf;
    if (mpfr_zero_p(x)) return 0;
    int sign = x->_mpfr_sign;
    long e = x->_mpfr_exp;
    if (e > 16384)
        return r == MPFR_RNDN || away(sign, r) ? quad_inf : quad_inf - 1;
    if (e < -16494) return away(sign, r) ? 1 : 0;

    /* Select the destination grid before rounding, including the halfway
     * binade below the least subnormal. The shift is bounded by precision. */
    long normal = e < -16381 ? -16381 : e;
    mpz_t m, d;
    mpz_inits(m, d, NULL);
    long shift = unpack(m, x) - (normal - 113);
    if (shift < 0) {
        mpz_setbit(d, -shift);
        quotient(m, d, sign < 0, r, 0);
    } else mpz_mul_2exp(m, m, shift);

    /* At most 113 bits plus a carry. Adding the implicit bit to the
     * exponent handles the first normal and a carry into infinity. */
    quad_word rounded = ((quad_word)mpz_getlimbn(m, 1) << 64) | mpz_getlimbn(m, 0);
    mpz_clears(m, d, NULL);
    return (quad_word)(normal + 16381) * quad_unit + rounded;
}

_Float128 mpfr_get_float128(mpfr_srcptr x, mpfr_rnd_t r) {
    quad_word raw = quad_magnitude(x, r) | ((quad_word)(x->_mpfr_sign < 0) << 127);
    _Float128 value;
    memcpy(&value, &raw, sizeof value);
    return value;
}
