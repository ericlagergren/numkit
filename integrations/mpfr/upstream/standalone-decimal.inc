/* Native BID conversions for the standalone test objects. Keep the
 * coefficient and quantum private to this IEEE interchange boundary. */
typedef unsigned __int128 bid_word;
_Static_assert(sizeof(_Decimal64) == 8 && sizeof(_Decimal128) == 16, "BID storage");

struct bid_format {
    int width, low, digits, bias, top;
    int min_exp, max_exp;
    bid_word limit;
};
/* The binary cutoffs are -bit_length(10^bias) and
 * bit_length(10^(top + digits)), respectively. */
static const struct bid_format native64 = {
    64, 53, 16, 398, 369, -1323, 1279, 10000000000000000UL
};
static const struct bid_format native128 = {
    128, 113, 34, 6176, 6111, -20517, 20414,
    (bid_word)100000000000000000UL * 100000000000000000UL
};

/* Multiply n by 5^power as a ratio. The matching power of two stays
 * separate so only the final destination grid requires rounding. */
static void bid_scale(mpz_ptr n, mpz_ptr d, long power) {
    if (power < 0) mpz_ui_pow_ui(d, 5, -power);
    else {
        mpz_ui_pow_ui(d, 5, power);
        mpz_mul(n, n, d);
        mpz_set_ui(d, 1);
    }
}

static int bid_set(mpfr_ptr x, bid_word raw, const struct bid_format *f, mpfr_rnd_t r) {
    bid_word sign_bit = (bid_word)1 << (f->width - 1);
    int sign = raw & sign_bit ? -1 : 1;
    raw &= sign_bit - 1;
    int prefix = raw >> (f->width - 6);
    if (prefix >= 30) {
        if (prefix == 30) mpfr_set_inf(x, sign);
        else mpfr_set_nan(x);
        return 0;
    }

    /* Steering moves the exponent down two places and supplies an
     * implicit high coefficient bit. Noncanonical finite inputs are zero. */
    bid_word high = (bid_word)1 << f->low;
    int steered = prefix >= 24;
    int shift = f->low - 2 * steered;
    bid_word coefficient = raw & (((bid_word)1 << shift) - 1);
    if (steered) {
        coefficient |= high;
        raw ^= (bid_word)3 << (f->width - 3);
    }
    if (!coefficient || coefficient >= f->limit) {
        mpfr_set_zero(x, sign);
        return 0;
    }
    long q = (long)(raw >> shift) - f->bias;
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    mpz_import(n, 1, 1, sizeof coefficient, 0, 0, &coefficient);
    bid_scale(n, d, q);
    int t = store(x, n, d, q, sign, r);
    mpz_clears(n, d, NULL);
    return t;
}

static bid_word bid_finite(const struct bid_format *f, bid_word n, long q) {
    bid_word high = (bid_word)1 << f->low;
    bid_word biased = q + f->bias;
    if (n < high) return (biased << f->low) | n;
    return ((bid_word)3 << (f->width - 3)) | (biased << (f->low - 2)) | (n - high);
}

static bid_word bid_magnitude(mpfr_srcptr x, const struct bid_format *f, mpfr_rnd_t r) {
    bid_word tag = (bid_word)1 << (f->width - 6);
    if (mpfr_nan_p(x)) return 31 * tag;
    if (mpfr_inf_p(x)) return 30 * tag;
    if (mpfr_zero_p(x)) return bid_finite(f, 0, 0);

    if (r == MPFR_RNDF) r = MPFR_RNDN;
    int outward = away(x->_mpfr_sign, r);
    bid_word overflow = outward || r == MPFR_RNDN
        ? 30 * tag : bid_finite(f, f->limit - 1, f->top);

    /* Beyond these cutoffs the magnitude exceeds the last decade or
     * falls below half the first spacing. Like MPFR 4.2.1, preserve flags
     * on these shortcuts. Never shift by an unbounded input exponent. */
    long e = x->_mpfr_exp;
    if (e > f->max_exp) return overflow;
    if (e < f->min_exp) return outward ? 1 : 0;

    /* Estimate q using log10(2), then correct by exact comparisons.
     * Round |x| / 10^q just once, never below the subnormal spacing. */
    long q = e * 30103 / 100000 - f->digits;
    if (q < -f->bias) q = -f->bias;
    mpz_t n, d, threshold;
    mpz_inits(n, d, threshold, NULL);
    long shift = unpack(n, x) - q;
    bid_scale(n, d, -q);
    if (shift < 0) mpz_mul_2exp(d, d, -shift);
    else mpz_mul_2exp(n, n, shift);
    mpz_ui_pow_ui(threshold, 10, f->digits - 1);
    mpz_mul(threshold, threshold, d);
    while (q > -f->bias && mpz_cmp(n, threshold) < 0) {
        --q;
        mpz_mul_ui(n, n, 10);
    }
    mpz_mul_ui(threshold, threshold, 10);
    while (mpz_cmp(n, threshold) >= 0) {
        ++q;
        mpz_mul_ui(d, d, 10);
        mpz_mul_ui(threshold, threshold, 10);
    }
    if (quotient(n, d, mpfr_signbit(x), r, 0)) flags |= MPFR_FLAGS_INEXACT;
    bid_word rounded = ((bid_word)mpz_getlimbn(n, 1) << 64) | mpz_getlimbn(n, 0);
    mpz_clears(n, d, threshold, NULL);
    if (rounded == f->limit) {
        rounded /= 10;
        ++q;
    }
    return q > f->top ? overflow : bid_finite(f, rounded, q);
}

#define NATIVE_DECIMAL(width, word) \
    int mpfr_set_decimal##width(mpfr_ptr x, _Decimal##width y, mpfr_rnd_t r) { \
        word raw; \
        memcpy(&raw, &y, sizeof raw); \
        return bid_set(x, raw, &native##width, r); \
    } \
    _Decimal##width mpfr_get_decimal##width(mpfr_srcptr x, mpfr_rnd_t r) { \
        word raw = bid_magnitude(x, &native##width, r); \
        if (!mpfr_nan_p(x) && mpfr_signbit(x)) raw |= (word)1 << (width - 1); \
        _Decimal##width y; \
        memcpy(&y, &raw, sizeof y); \
        return y; \
    }
NATIVE_DECIMAL(64, uint64_t)
NATIVE_DECIMAL(128, bid_word)
#undef NATIVE_DECIMAL
