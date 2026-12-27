/* Argument rules for one BID format. Included once for each value of N. */

#define JOIN3(a, b, c) a##b##c
#define EXPAND(a, b, c) JOIN3(a, b, c)
#define FN(name) EXPAND(numkit_bid, N, _##name)
#define WORD EXPAND(numkit_bid, N, )

static WORD EXPAND(read, N, )(const char *text) {
    return FN(parse)(text, strlen(text), NUMKIT_ROUNDING_HALF_EVEN).value;
}

static void EXPAND(rules, N, )(void) {
    static const int32_t bad[] = {-1, 10, INT32_MIN, INT32_MAX};
    const uint32_t invalid = NUMKIT_STATUS_INVALID_CONTEXT | NUMKIT_STATUS_INVALID_OPERATION;
    const uint32_t syntax = NUMKIT_STATUS_CONVERSION_SYNTAX | NUMKIT_STATUS_INVALID_OPERATION;
    FN(result) (*const unary[])(WORD, int32_t) = {
        FN(sqrt), FN(cbrt), FN(exp), FN(exp2), FN(expm1), FN(log), FN(log1p), FN(log2),
        FN(log10), FN(sin), FN(cos), FN(tan), FN(sinpi), FN(cospi), FN(asin), FN(acos),
        FN(atan), FN(sinh), FN(cosh), FN(tanh), FN(asinh), FN(acosh), FN(atanh),
    };
    FN(result) (*const binary[])(WORD, WORD, int32_t) = {
        FN(add), FN(sub), FN(mul), FN(div), FN(quantize), FN(log_base), FN(pow), FN(powr),
        FN(atan2),
    };
    WORD one = EXPAND(read, N, )("1");
    WORD nan = EXPAND(read, N, )("NaN");
    WORD payload = EXPAND(read, N, )("-NaN5");

    /* A mode is checked even for a NaN operand. */
    for (size_t i = 0; i < COUNT(bad); i++) {
        int32_t mode = bad[i];
        for (size_t j = 0; j < COUNT(unary) + COUNT(binary); j++) {
            for (int k = 0; k < 2; k++) {
                WORD x = k == 0 ? one : payload;
                FN(result) z = j < COUNT(unary) ? unary[j](x, mode)
                                                : binary[j - COUNT(unary)](x, one, mode);
                CHECK_SAME(z.value, nan);
                CHECK(z.flags == invalid);
            }
        }
        FN(result) z = FN(fma)(one, one, one, mode);
        CHECK_SAME(z.value, nan);
        CHECK(z.flags == invalid);
        z = FN(parse)("1", 1, mode);
        CHECK_SAME(z.value, nan);
        CHECK(z.flags == invalid);
        z = FN(quantize_scale)(one, 2, mode);
        CHECK_SAME(z.value, nan);
        CHECK(z.flags == invalid);
        FN(sincos_result) pair = FN(sincos)(one, mode);
        CHECK_SAME(pair.sin, nan);
        CHECK_SAME(pair.cos, nan);
        CHECK(pair.flags == invalid);
    }

    /* Text has an explicit length. */
    const int32_t even = NUMKIT_ROUNDING_HALF_EVEN;
    FN(result) twelve = FN(parse)("1234", 2, even);
    CHECK(FN(compare)(twelve.value, EXPAND(read, N, )("12")).value == NUMKIT_ORDER_EQUAL);
    CHECK(twelve.flags == 0);
    const struct {
        const char *text;
        size_t len;
    } malformed[] = {
        {NULL, 0}, {NULL, 3}, {"", 0}, {"12", 3}, {"1\0002", 3}, {"\xff", 1}, {"1\xc3", 2},
        {" 1", 2}, {"1 ", 2}, {"1", SIZE_MAX},
    };
    for (size_t i = 0; i < COUNT(malformed); i++) {
        FN(result) z = FN(parse)(malformed[i].text, malformed[i].len, even);
        CHECK_SAME(z.value, nan);
        CHECK(z.flags == syntax);
        FN(checked) exact = FN(parse_quantum)(malformed[i].text, malformed[i].len);
        CHECK_SAME(exact.value, nan);
        CHECK(exact.error == NUMKIT_ERROR_INVALID);
    }

    /* Input is no longer limited by a 64-byte text box. */
    char long_input[128];
    memset(long_input, '0', sizeof long_input);
    long_input[sizeof long_input - 1] = '1';
    FN(checked) parsed = FN(parse_quantum)(long_input, sizeof long_input);
    CHECK(parsed.error == NUMKIT_ERROR_NONE);
    CHECK_SAME(parsed.value, one);

    /* A trailing zero still counts when preserving the quantum. */
    const char *long_one = "1.0000000000000000000000000000000000";
    CHECK(FN(parse_quantum)(long_one, strlen(long_one)).error == NUMKIT_ERROR_INEXACT);
    CHECK(FN(parse_quantum)("1e9999", 6).error == NUMKIT_ERROR_RANGE);
    FN(checked) amount = FN(parse_quantum)("12.345", 6);
    CHECK(amount.error == NUMKIT_ERROR_NONE);
    FN(result) cents = FN(quantize_scale)(amount.value, 2, even);
    WORD expected = EXPAND(read, N, )("12.34");
    CHECK_SAME(cents.value, expected);
    CHECK(cents.flags == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED));
    FN(result) hundreds = FN(quantize_scale)(EXPAND(read, N, )("150"), -2, even);
    expected = EXPAND(read, N, )("2E+2");
    CHECK_SAME(hundreds.value, expected);
    CHECK(hundreds.flags == cents.flags);
    CHECK(FN(quantize_scale)(one, INT32_MIN, even).flags == NUMKIT_STATUS_INVALID_OPERATION);

    /* The caller decides whether and where to accumulate. */
    FN(result) third = FN(div)(one, EXPAND(read, N, )("3"), even);
    CHECK(third.flags == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED));
    FN(result) pole = FN(div)(one, EXPAND(read, N, )("0"), even);
    CHECK(pole.flags == NUMKIT_STATUS_DIVISION_BY_ZERO);
    CHECK((third.flags | pole.flags) == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED |
                                         NUMKIT_STATUS_DIVISION_BY_ZERO));
    CHECK(FN(add)(one, one, even).flags == 0);
}

#undef JOIN3
#undef EXPAND
#undef FN
#undef WORD
#undef N
