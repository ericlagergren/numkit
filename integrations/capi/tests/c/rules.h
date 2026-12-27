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
    WORD one = EXPAND(read, N, )("1");
    WORD nan = EXPAND(read, N, )("NaN");
    uint32_t flags = 0;

    /* A mode is checked before anything else, even for a NaN operand. */
    for (size_t i = 0; i < COUNT(bad); i++) {
        int32_t mode = bad[i];
        WORD z[9];
        uint32_t raised[COUNT(z)];
        memset(raised, 0, sizeof raised);
        z[0] = FN(add)(one, one, mode, &raised[0]);
        z[1] = FN(sub)(one, one, mode, &raised[1]);
        z[2] = FN(mul)(one, one, mode, &raised[2]);
        z[3] = FN(div)(one, one, mode, &raised[3]);
        z[4] = FN(fma)(one, one, one, mode, &raised[4]);
        z[5] = FN(sqrt)(one, mode, &raised[5]);
        z[6] = FN(quantize)(one, one, mode, &raised[6]);
        z[7] = FN(parse)("1", 1, mode, &raised[7]);
        z[8] = FN(sqrt)(EXPAND(read, N, )("-NaN5"), mode, &raised[8]);
        for (size_t j = 0; j < COUNT(z); j++) {
            CHECK_SAME(z[j], nan);
            CHECK(raised[j] == invalid);
        }
        WORD z0 = FN(add)(one, one, mode, NULL);
        CHECK_SAME(z0, nan);
    }

    /* Text has an explicit length. */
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
