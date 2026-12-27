#include "numkit_bid64.h"

#include <assert.h>
#include <limits.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

_Static_assert(sizeof(NumkitBid64Text) == 64, "text layout");
_Static_assert(sizeof(NumkitBid64Result) == 16, "result layout");
_Static_assert(offsetof(NumkitBid64Result, bits) == 0, "bits offset");
_Static_assert(offsetof(NumkitBid64Result, flags) == 8, "flags offset");
_Static_assert(offsetof(NumkitBid64Result, error) == 10, "error offset");
_Static_assert(offsetof(NumkitBid64Result, reserved) == 11, "reserved offset");

static NumkitBid64Text text(const char *s) {
    NumkitBid64Text input = {0};
    size_t len = strlen(s);
    assert(len < sizeof(input.bytes));
    memcpy(input.bytes, s, len);
    return input;
}

static uint64_t exact(const char *s) {
    NumkitBid64Result result = numkit_value_bid64_parse_exact(text(s));
    assert(result.error == NUMKIT_VALUE_OK && result.flags == 0);
    return result.bits;
}

static void check(NumkitBid64Result result, const char *s, uint16_t flags) {
    assert(result.error == NUMKIT_VALUE_OK);
    assert(result.flags == flags);
    for (size_t i = 0; i < sizeof(result.reserved); ++i) {
        assert(result.reserved[i] == 0);
    }
    NumkitBid64Text value = numkit_value_bid64_format(result.bits);
    assert(memchr(value.bytes, 0, sizeof(value.bytes)) != NULL);
    assert(strcmp((const char *)value.bytes, s) == 0);
    assert(exact(s) == result.bits);
    for (size_t i = strlen(s); i < sizeof(value.bytes); ++i) {
        assert(value.bytes[i] == 0);
    }
}

static void parsing(void) {
    const uint8_t even = NUMKIT_VALUE_ROUND_HALF_EVEN;
    const uint16_t lost = NUMKIT_VALUE_STATUS_INEXACT | NUMKIT_VALUE_STATUS_ROUNDED;
    assert(exact("1") == UINT64_C(0x31c0000000000001));
    check(numkit_value_bid64_parse_exact(text("-0.00")), "-0.00", 0);
    check(numkit_value_bid64_parse_exact(text("-sNaN42")), "-sNaN42", 0);
    check(numkit_value_bid64_parse_exact(text("-1E-398")), "-1E-398", 0);
    const NumkitBid64Text midpoint = text("1.0000000000000005");
    assert(numkit_value_bid64_parse_exact(midpoint).error == NUMKIT_VALUE_INEXACT_INPUT);
    check(numkit_value_bid64_parse_round(midpoint, even), "1.000000000000000", lost);
    check(numkit_value_bid64_parse_round(midpoint, NUMKIT_VALUE_ROUND_CEILING), "1.000000000000001", lost);
    const NumkitBid64Text trailing = text("1.0000000000000000");
    assert(numkit_value_bid64_parse_exact(trailing).error == NUMKIT_VALUE_INEXACT_INPUT);
    check(numkit_value_bid64_parse_round(trailing, even), "1.000000000000000", NUMKIT_VALUE_STATUS_ROUNDED);
    assert(numkit_value_bid64_parse_exact(text("1e385")).error == NUMKIT_VALUE_RANGE);
    check(numkit_value_bid64_parse_round(text("1e385"), even), "Infinity", lost | NUMKIT_VALUE_STATUS_OVERFLOW);

    NumkitBid64Text input;
    memset(input.bytes, '1', sizeof(input.bytes));
    assert(numkit_value_bid64_parse_exact(input).error == NUMKIT_VALUE_BAD_TEXT);
    assert(numkit_value_bid64_parse_round(input, even).error == NUMKIT_VALUE_BAD_TEXT);
    assert(numkit_value_bid64_parse_round(input, 255).error == NUMKIT_VALUE_BAD_MODE);
    memset(input.bytes, '0', sizeof(input.bytes));
    input.bytes[62] = '1';
    input.bytes[63] = 0;
    assert(numkit_value_bid64_parse_exact(input).bits == exact("1"));
    input.bytes[0] = 255;
    assert(numkit_value_bid64_parse_exact(input).error == NUMKIT_VALUE_BAD_TEXT);
    assert(numkit_value_bid64_parse_exact(text("1e")).error == NUMKIT_VALUE_BAD_TEXT);
}

static void arithmetic(void) {
    const uint8_t even = NUMKIT_VALUE_ROUND_HALF_EVEN;
    const uint16_t lost = NUMKIT_VALUE_STATUS_INEXACT | NUMKIT_VALUE_STATUS_ROUNDED;
    const uint64_t one = exact("1");
    const uint64_t zero = exact("0");
    check(numkit_value_bid64_add(exact("0.1"), exact("0.2"), even), "0.3", 0);
    check(numkit_value_bid64_sub(exact("2.00"), one, even), "1.00", 0);
    check(numkit_value_bid64_mul(exact("1.25"), exact("2"), even), "2.50", 0);
    check(numkit_value_bid64_div(one, exact("3"), even), "0.3333333333333333", lost);
    check(numkit_value_bid64_div(one, exact("-0"), even), "-Infinity", NUMKIT_VALUE_STATUS_DIVISION_BY_ZERO);
    check(numkit_value_bid64_div(zero, zero, even), "NaN",
          NUMKIT_VALUE_STATUS_INVALID_OPERATION | NUMKIT_VALUE_STATUS_DIVISION_UNDEFINED);
    check(numkit_value_bid64_fma(exact("1.000000000000001"), exact("0.999999999999999"),
                           exact("-1"), even), "-1E-30", 0);
    check(numkit_value_bid64_quantize(exact("150"), -2, even), "2E+2", lost);
    check(numkit_value_bid64_quantize(one, INT32_MIN, even), "NaN", NUMKIT_VALUE_STATUS_INVALID_OPERATION);
    assert(numkit_value_bid64_div(one, zero, 255).error == NUMKIT_VALUE_BAD_MODE);
}

static void modes(void) {
    static const struct {
        uint8_t code;
        const char *positive;
        const char *negative;
    } cases[] = {
        {NUMKIT_VALUE_ROUND_HALF_EVEN, "2", "-2"},
        {NUMKIT_VALUE_ROUND_HALF_UP, "3", "-3"},
        {NUMKIT_VALUE_ROUND_HALF_DOWN, "2", "-2"},
        {NUMKIT_VALUE_ROUND_HALF_CEILING, "3", "-2"},
        {NUMKIT_VALUE_ROUND_HALF_FLOOR, "2", "-3"},
        {NUMKIT_VALUE_ROUND_DOWN, "2", "-2"},
        {NUMKIT_VALUE_ROUND_UP, "3", "-3"},
        {NUMKIT_VALUE_ROUND_CEILING, "3", "-2"},
        {NUMKIT_VALUE_ROUND_FLOOR, "2", "-3"},
        {NUMKIT_VALUE_ROUND_ZERO_FIVE_UP, "2", "-2"},
    };
    const uint16_t lost = NUMKIT_VALUE_STATUS_INEXACT | NUMKIT_VALUE_STATUS_ROUNDED;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        check(numkit_value_bid64_quantize(exact("2.5"), 0, cases[i].code), cases[i].positive, lost);
        check(numkit_value_bid64_quantize(exact("-2.5"), 0, cases[i].code), cases[i].negative, lost);
    }
    check(numkit_value_bid64_quantize(exact("5.01"), 0, NUMKIT_VALUE_ROUND_ZERO_FIVE_UP), "6", lost);
}

int main(void) {
    parsing();
    arithmetic();
    modes();
    puts("C decimal64 checks passed");
    return 0;
}
