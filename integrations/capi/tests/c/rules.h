/* Argument rules for one BID format. Included once for each value of N. */

#define JOIN3(a, b, c) a##b##c
#define EXPAND(a, b, c) JOIN3(a, b, c)
#define FN(name) EXPAND(numkit_bid, N, _##name)
#define WORD EXPAND(numkit_bid, N, )

static WORD EXPAND(read, N, )(const char *text) {
    return FN(parse)(text, strlen(text), NUMKIT_ROUNDING_HALF_EVEN, NULL);
}

static void EXPAND(rules, N, )(void) {
    static const int32_t bad[] = {-1, 10, INT32_MIN, INT32_MAX};
    const uint32_t invalid = NUMKIT_STATUS_INVALID_CONTEXT | NUMKIT_STATUS_INVALID_OPERATION;
    const uint32_t syntax = NUMKIT_STATUS_CONVERSION_SYNTAX | NUMKIT_STATUS_INVALID_OPERATION;
    WORD (*const unary[])(WORD, int32_t, uint32_t *) = {
        FN(sqrt), FN(cbrt), FN(exp), FN(exp2), FN(expm1), FN(log), FN(log1p), FN(log2),
        FN(log10), FN(sin), FN(cos), FN(tan), FN(sinpi), FN(cospi), FN(asin), FN(acos),
        FN(atan), FN(sinh), FN(cosh), FN(tanh), FN(asinh), FN(acosh), FN(atanh),
    };
    WORD (*const binary[])(WORD, WORD, int32_t, uint32_t *) = {
        FN(add), FN(sub), FN(mul), FN(div), FN(quantize), FN(log_base), FN(pow), FN(powr),
        FN(atan2),
    };
    WORD one = EXPAND(read, N, )("1");
    WORD nan = EXPAND(read, N, )("NaN");
    WORD payload = EXPAND(read, N, )("-NaN5");
    uint32_t flags = 0;

    /* A mode is checked before anything else, even for a NaN operand. */
    for (size_t i = 0; i < COUNT(bad); i++) {
        int32_t mode = bad[i];
        WORD z;
        for (size_t j = 0; j < COUNT(unary) + COUNT(binary); j++) {
            for (int k = 0; k < 2; k++) {
                WORD x = k == 0 ? one : payload;
                flags = 0;
                z = j < COUNT(unary) ? unary[j](x, mode, &flags)
                                     : binary[j - COUNT(unary)](x, one, mode, &flags);
                CHECK_SAME(z, nan);
                CHECK(flags == invalid);
            }
        }
        flags = 0;
        z = FN(fma)(one, one, one, mode, &flags);
        CHECK_SAME(z, nan);
        CHECK(flags == invalid);
        flags = 0;
        z = FN(parse)("1", 1, mode, &flags);
        CHECK_SAME(z, nan);
        CHECK(flags == invalid);
        WORD other = one;
        z = one;
        flags = 0;
        FN(sincos)(one, mode, &z, &other, &flags);
        CHECK_SAME(z, nan);
        CHECK_SAME(other, nan);
        CHECK(flags == invalid);
        z = FN(add)(one, one, mode, NULL);
        CHECK_SAME(z, nan);
    }

    /* Text has an explicit length. */
    flags = 0;
    WORD twelve = FN(parse)("1234", 2, NUMKIT_ROUNDING_HALF_EVEN, &flags);
    CHECK(FN(compare)(twelve, EXPAND(read, N, )("12"), NULL) == NUMKIT_ORDER_EQUAL);
    CHECK(flags == 0);
    const struct {
        const char *text;
        size_t len;
    } malformed[] = {
        {NULL, 0}, {NULL, 3}, {"", 0}, {"12", 3}, {"1\0002", 3}, {"\xff", 1}, {"1\xc3", 2},
        {" 1", 2}, {"1 ", 2}, {"1", SIZE_MAX},
    };
    for (size_t i = 0; i < COUNT(malformed); i++) {
        flags = 0;
        WORD z = FN(parse)(malformed[i].text, malformed[i].len, NUMKIT_ROUNDING_FLOOR, &flags);
        CHECK_SAME(z, nan);
        CHECK(flags == syntax);
    }

    /* Flags are only ever added. A caller's mask acts as the traps. */
    const uint32_t traps = NUMKIT_STATUS_DIVISION_BY_ZERO;
    WORD three = EXPAND(read, N, )("3");
    flags = 0;
    WORD third = FN(div)(one, three, NUMKIT_ROUNDING_HALF_EVEN, &flags);
    CHECK(flags == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED));
    CHECK((flags & traps) == 0);
    FN(div)(one, EXPAND(read, N, )("0"), NUMKIT_ROUNDING_HALF_EVEN, &flags);
    CHECK((flags & traps) == NUMKIT_STATUS_DIVISION_BY_ZERO);
    third = FN(add)(one, one, NUMKIT_ROUNDING_HALF_EVEN, &flags);
    CHECK(flags == (NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED |
                    NUMKIT_STATUS_DIVISION_BY_ZERO));
    CHECK(FN(class)(third) == NUMKIT_CLASS_POSITIVE_NORMAL);
}

#undef JOIN3
#undef EXPAND
#undef FN
#undef WORD
#undef N
