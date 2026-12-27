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
    CHECK(sizeof(numkit_order) == 4 && sizeof(numkit_class) == 4);
    CHECK(sizeof(numkit_rounding) == 4);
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
        uint32_t flags = 0;
        uint64_t lo = 1, hi = 1;
        numkit_bid32 a = numkit_bid32_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN, &flags);
        numkit_bid64 b = numkit_bid64_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN, &flags);
        numkit_bid128 c = numkit_bid128_parse(text, len, NUMKIT_ROUNDING_HALF_EVEN, &flags);
        CHECK(flags == 0);
        CHECK(numkit_bid32_to_bits(a) == known[i].w32 && a.bits == known[i].w32);
        CHECK(numkit_bid64_to_bits(b) == known[i].w64 && b.bits == known[i].w64);
        numkit_bid128_to_bits(c, &lo, &hi);
        CHECK(lo == known[i].lo && c.lo == lo);
        CHECK(hi == known[i].hi && c.hi == hi);
    }
}

static void pointers(void) {
    numkit_bid128 x = numkit_bid128_from_bits(1, 2);
    uint64_t lo = 0, hi = 0;
    CHECK(x.lo == 1 && x.hi == 2);
    numkit_bid128_to_bits(x, NULL, NULL);
    numkit_bid128_to_bits(x, &lo, NULL);
    CHECK(lo == 1 && hi == 0);
    numkit_bid128_to_bits(x, NULL, &hi);
    CHECK(hi == 2);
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
    pointers();
    rules32();
    rules64();
    rules128();
    return check_result();
}
