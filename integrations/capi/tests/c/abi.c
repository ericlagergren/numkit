/* Layouts, published numbers, known encodings and pointer rules. */
#include "check.h"

#ifndef __cplusplus
#include <stdalign.h>
#endif

static void layouts(void) {
    CHECK(sizeof(numkit_bid32) == 4 && alignof(numkit_bid32) == alignof(uint32_t));
    CHECK(sizeof(numkit_bid64) == 8 && alignof(numkit_bid64) == alignof(uint64_t));
    CHECK(sizeof(numkit_bid128) == 16 && alignof(numkit_bid128) == alignof(uint64_t));
    CHECK(offsetof(numkit_bid128, lo) == 0 && offsetof(numkit_bid128, hi) == 8);
    CHECK(offsetof(numkit_bid32_result, flags) == 4);
    CHECK(offsetof(numkit_bid64_result, flags) == 8);
    CHECK(offsetof(numkit_bid128_result, flags) == 16);
    CHECK(offsetof(numkit_bid32_checked, error) == 4);
    CHECK(offsetof(numkit_bid64_checked, error) == 8);
    CHECK(offsetof(numkit_bid128_checked, error) == 16);
    CHECK(offsetof(numkit_comparison, flags) == 4 && sizeof(numkit_comparison) == 8);
    CHECK(offsetof(numkit_scaled128_result, error) == 24);
    CHECK(offsetof(numkit_decimal_result, flags) == sizeof(void *));
    CHECK(offsetof(numkit_decimal_log_gamma_result, sign) == sizeof(void *));
    CHECK(offsetof(numkit_decimal_log_gamma_result, flags) == sizeof(void *) + 4);
    if (alignof(uint64_t) == 8) {
        CHECK(sizeof(numkit_bid32_result) == 8);
        CHECK(sizeof(numkit_bid64_result) == 16);
        CHECK(sizeof(numkit_bid128_result) == 24);
        CHECK(sizeof(numkit_scaled128_result) == 32);
        CHECK(sizeof(numkit_bid32_sincos_result) == 12);
        CHECK(sizeof(numkit_bid64_sincos_result) == 24);
        CHECK(sizeof(numkit_bid128_sincos_result) == 40);
    }
    CHECK(sizeof(numkit_order) == 4 && sizeof(numkit_class) == 4);
    CHECK(sizeof(numkit_rounding) == 4 && sizeof(numkit_error) == 4);
    CHECK(sizeof(numkit_scaled128) == 24 && alignof(numkit_scaled128) == alignof(uint64_t));
    CHECK(offsetof(numkit_scaled128, lo) == 0 && offsetof(numkit_scaled128, hi) == 8);
    CHECK(offsetof(numkit_scaled128, scale) == 16 && offsetof(numkit_scaled128, reserved) == 20);
}

/* These numbers must never change. */
static void constants(void) {
    CHECK(NUMKIT_STATUS_CLAMPED == 0x0001);
    CHECK(NUMKIT_STATUS_CONVERSION_SYNTAX == 0x0002);
    CHECK(NUMKIT_STATUS_DIVISION_BY_ZERO == 0x0004);
    CHECK(NUMKIT_STATUS_DIVISION_IMPOSSIBLE == 0x0008);
    CHECK(NUMKIT_STATUS_DIVISION_UNDEFINED == 0x0010);
    CHECK(NUMKIT_STATUS_INEXACT == 0x0020);
    CHECK(NUMKIT_STATUS_INVALID_OPERATION == 0x0040);
    CHECK(NUMKIT_STATUS_OVERFLOW == 0x0080);
    CHECK(NUMKIT_STATUS_ROUNDED == 0x0100);
    CHECK(NUMKIT_STATUS_SUBNORMAL == 0x0200);
    CHECK(NUMKIT_STATUS_UNDERFLOW == 0x0400);
    CHECK(NUMKIT_STATUS_INSUFFICIENT_STORAGE == 0x0800);
    CHECK(NUMKIT_STATUS_INVALID_CONTEXT == 0x1000);
    CHECK(NUMKIT_STATUS_LOST_DIGITS == 0x2000);
    CHECK(NUMKIT_STATUS_INTERNAL == 0x80000000);

    CHECK(NUMKIT_ROUNDING_HALF_EVEN == 0);
    CHECK(NUMKIT_ROUNDING_HALF_UP == 1);
    CHECK(NUMKIT_ROUNDING_HALF_DOWN == 2);
    CHECK(NUMKIT_ROUNDING_HALF_CEILING == 3);
    CHECK(NUMKIT_ROUNDING_HALF_FLOOR == 4);
    CHECK(NUMKIT_ROUNDING_DOWN == 5);
    CHECK(NUMKIT_ROUNDING_UP == 6);
    CHECK(NUMKIT_ROUNDING_CEILING == 7);
    CHECK(NUMKIT_ROUNDING_FLOOR == 8);
    CHECK(NUMKIT_ROUNDING_ZERO_FIVE_UP == 9);

    CHECK(NUMKIT_CLASS_SIGNALING_NAN == 0);
    CHECK(NUMKIT_CLASS_QUIET_NAN == 1);
    CHECK(NUMKIT_CLASS_NEGATIVE_INFINITY == 2);
    CHECK(NUMKIT_CLASS_NEGATIVE_NORMAL == 3);
    CHECK(NUMKIT_CLASS_NEGATIVE_SUBNORMAL == 4);
    CHECK(NUMKIT_CLASS_NEGATIVE_ZERO == 5);
    CHECK(NUMKIT_CLASS_POSITIVE_ZERO == 6);
    CHECK(NUMKIT_CLASS_POSITIVE_SUBNORMAL == 7);
    CHECK(NUMKIT_CLASS_POSITIVE_NORMAL == 8);
    CHECK(NUMKIT_CLASS_POSITIVE_INFINITY == 9);

    CHECK(NUMKIT_ERROR_NONE == 0);
    CHECK(NUMKIT_ERROR_RANGE == 1);
    CHECK(NUMKIT_ERROR_INEXACT == 2);
    CHECK(NUMKIT_ERROR_NON_FINITE == 3);
    CHECK(NUMKIT_ERROR_INVALID == 4);
    CHECK(NUMKIT_ERROR_DIVISION_BY_ZERO == 5);
    CHECK(NUMKIT_ERROR_INVALID_ROUNDING == 6);
    CHECK(NUMKIT_ERROR_INTERNAL == 7);

    CHECK(NUMKIT_ORDER_LESS == -1);
    CHECK(NUMKIT_ORDER_EQUAL == 0);
    CHECK(NUMKIT_ORDER_GREATER == 1);
    CHECK(NUMKIT_ORDER_UNORDERED == 2);
}

/* Words worked out by hand from the field layout in IEEE 754-2019, 3.5.2. */
static void encodings(void) {
    static const struct {
        const char *text;
        uint32_t w32;
        uint64_t w64;
        uint64_t hi, lo;
    } known[] = {
        /* The exponent biases are 101, 398 and 6176. */
        {"1", 0x32800001, 0x31c0000000000001, 0x3040000000000000, 1},
        {"-7.50", 0xb18002ee, 0xb1800000000002ee, 0xb03c000000000000, 0x2ee},
        {"0", 0x32800000, 0x31c0000000000000, 0x3040000000000000, 0},
        {"-0", 0xb2800000, 0xb1c0000000000000, 0xb040000000000000, 0},
        {"Infinity", 0x78000000, 0x7800000000000000, 0x7800000000000000, 0},
        {"-Infinity", 0xf8000000, 0xf800000000000000, 0xf800000000000000, 0},
        {"NaN", 0x7c000000, 0x7c00000000000000, 0x7c00000000000000, 0},
        {"-NaN123", 0xfc00007b, 0xfc0000000000007b, 0xfc00000000000000, 123},
        {"sNaN", 0x7e000000, 0x7e00000000000000, 0x7e00000000000000, 0},
        /* The leading digit 9 moves the exponent in the narrow formats. */
        {"9999999", 0x6cb8967f, 0x31c000000098967f, 0x3040000000000000, 9999999},
    };
    for (size_t i = 0; i < COUNT(known); i++) {
        const char *text = known[i].text;
        size_t len = strlen(text);
        numkit_bid32_result a = numkit_bid32_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN);
        numkit_bid64_result b = numkit_bid64_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN);
        numkit_bid128_result c = numkit_bid128_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN);
        CHECK((a.flags | b.flags | c.flags) == 0);
        CHECK(numkit_bid32_to_bits(a.value) == known[i].w32 && a.value.bits == known[i].w32);
        CHECK(numkit_bid64_to_bits(b.value) == known[i].w64 && b.value.bits == known[i].w64);
        CHECK(c.value.lo == known[i].lo && c.value.hi == known[i].hi);
        numkit_bid64_checked exact = numkit_bid64_parse_quantum(text, len);
        CHECK(exact.error == NUMKIT_ERROR_NONE);
        CHECK_SAME(exact.value, b.value);
    }
}

static void scaled(void) {
    const int32_t mode = NUMKIT_ROUNDING_HALF_EVEN;
    numkit_scaled128 x = numkit_scaled128_new(-150, 2);
    CHECK(x.lo == (uint64_t)-150 && x.hi == UINT64_MAX && x.scale == 2 && x.reserved == 0);

    /* A bad mode is an error even where nothing would be rounded. */
    static const int32_t bad[] = {-1, 10, INT32_MIN, INT32_MAX};
    const numkit_error invalid = NUMKIT_ERROR_INVALID_ROUNDING;
    for (size_t i = 0; i < COUNT(bad); i++) {
        CHECK(numkit_scaled128_mul(x, x, bad[i]).error == invalid);
        CHECK(numkit_scaled128_div(x, x, bad[i]).error == invalid);
        CHECK(numkit_scaled128_div_to(x, x, 2, bad[i]).error == invalid);
        CHECK(numkit_scaled128_mul_div_to(x, x, x, 2, bad[i]).error == invalid);
        CHECK(numkit_scaled128_rescale(x, 2, bad[i]).error == invalid);
        CHECK(numkit_scaled128_parse("1", 1, bad[i]).error == invalid);
        CHECK(numkit_scaled128_parse("\xff", 1, bad[i]).error == invalid);
    }

    CHECK(numkit_scaled128_parse(NULL, 0, mode).error == NUMKIT_ERROR_INVALID);
    CHECK(numkit_scaled128_parse_exact(NULL, 5).error == NUMKIT_ERROR_INVALID);
    CHECK(numkit_scaled128_parse_exact("1", SIZE_MAX).error == NUMKIT_ERROR_INVALID);
    CHECK(numkit_scaled128_parse_exact("12", 3).error == NUMKIT_ERROR_INVALID);
    CHECK(numkit_scaled128_parse_exact("\xff", 1).error == NUMKIT_ERROR_INVALID);

    numkit_scaled128_result z = numkit_scaled128_parse_exact("1.2345", 4);
    CHECK(z.error == NUMKIT_ERROR_NONE);
    CHECK(z.value.lo == 123 && z.value.hi == 0 && z.value.scale == 2);
    z = numkit_scaled128_add(z.value, z.value);
    CHECK(z.error == NUMKIT_ERROR_NONE);
    CHECK(z.value.lo == 246 && z.value.hi == 0 && z.value.scale == 2);

    /* The ends of the scale range return promptly. */
    numkit_scaled128 tiny = numkit_scaled128_new(1, INT32_MAX);
    numkit_scaled128 huge = numkit_scaled128_new(1, INT32_MIN);
    CHECK(numkit_scaled128_compare(tiny, huge) == NUMKIT_ORDER_LESS);
    CHECK(numkit_scaled128_add(tiny, huge).error == NUMKIT_ERROR_INEXACT);
    CHECK(numkit_scaled128_mul(huge, huge, mode).error == NUMKIT_ERROR_RANGE);
    z = numkit_scaled128_mul(tiny, huge, mode);
    CHECK(z.error == NUMKIT_ERROR_NONE);
    CHECK(z.value.lo == 1 && z.value.hi == 0 && z.value.scale == -1);
    CHECK(numkit_scaled128_rescale(huge, INT32_MAX, mode).error == NUMKIT_ERROR_RANGE);
    z = numkit_scaled128_rescale(tiny, INT32_MIN, NUMKIT_ROUNDING_UP);
    CHECK(z.error == NUMKIT_ERROR_NONE);
    CHECK_SAME(z.value, huge);
    z = numkit_scaled128_rem(huge, tiny);
    CHECK(z.error == NUMKIT_ERROR_NONE);
    CHECK(z.value.lo == 0 && z.value.hi == 0);
}

#define N 32
#include "rules.h"
#define N 64
#include "rules.h"
#define N 128
#include "rules.h"

int main(void) {
    layouts();
    constants();
    encodings();
    scaled();
    rules32();
    rules64();
    rules128();
    return check_result();
}
