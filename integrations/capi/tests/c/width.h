/* Tests for one BID format. Included once for each value of N. */

#define JOIN3(a, b, c) a##b##c
#define EXPAND(a, b, c) JOIN3(a, b, c)
#define FN(name) EXPAND(numkit_bid, N, _##name)
#define WORD EXPAND(numkit_bid, N, )
#define TABLE EXPAND(table, N, )
#define ENTRY EXPAND(entry, N, )
#define PARSE_WORD EXPAND(word, N, )
#define RUN EXPAND(run, N, )
#define FINISH EXPAND(finish, N, )

typedef struct {
    const char *name;
    WORD (*unary)(WORD, int32_t, uint32_t *);
    WORD (*binary)(WORD, WORD, int32_t, uint32_t *);
    WORD (*ternary)(WORD, WORD, WORD, int32_t, uint32_t *);
    bool used;
} ENTRY;

#define UNARY(name) {#name, FN(name), NULL, NULL, false}
#define BINARY(name) {#name, NULL, FN(name), NULL, false}
#define TERNARY(name) {#name, NULL, NULL, FN(name), false}

static ENTRY TABLE[] = {
    BINARY(add), BINARY(sub), BINARY(mul), BINARY(div), TERNARY(fma), UNARY(sqrt), BINARY(quantize),
    UNARY(cbrt), UNARY(exp), UNARY(exp2), UNARY(expm1), UNARY(log), UNARY(log1p), UNARY(log2),
    UNARY(log10), BINARY(log_base), BINARY(pow), BINARY(powr), UNARY(sin), UNARY(cos), UNARY(tan),
    UNARY(sinpi), UNARY(cospi), UNARY(asin), UNARY(acos), UNARY(atan), BINARY(atan2), UNARY(sinh),
    UNARY(cosh), UNARY(tanh), UNARY(asinh), UNARY(acosh), UNARY(atanh),
};

/* The pair must match the separate functions. Null skips a result but not
 * its conditions. */
static void EXPAND(check_sincos, N, )(WORD x, int32_t mode) {
    uint32_t flags[4] = {0, 0, 0, 0};
    WORD s = FN(sin)(x, mode, &flags[0]);
    WORD c = FN(cos)(x, mode, &flags[0]);
    WORD sin, cos;
    FN(sincos)(x, mode, &sin, &cos, &flags[1]);
    CHECK_SAME(sin, s);
    CHECK_SAME(cos, c);
    memset(&sin, 0xa5, sizeof sin);
    memset(&cos, 0xa5, sizeof cos);
    FN(sincos)(x, mode, &sin, NULL, &flags[2]);
    FN(sincos)(x, mode, NULL, &cos, &flags[3]);
    CHECK_SAME(sin, s);
    CHECK_SAME(cos, c);
    FN(sincos)(x, mode, NULL, NULL, NULL);
    for (size_t i = 1; i < COUNT(flags); i++) {
        CHECK(flags[i] == flags[0]);
    }
}

/* Call the function in every listed mode, with and without flags. */
static void EXPAND(arithmetic, N, )(const char *name, char **field, size_t fields) {
    REQUIRE(fields >= 4 && fields <= 6);
    WORD expected = PARSE_WORD(field[fields - 2]);
    uint32_t raised = flags_field(field[fields - 1]);
    size_t args = fields - 3;
    WORD x[3];
    ENTRY *entry = NULL;
    memset(x, 0, sizeof x);
    if (strcmp(name, "parse") != 0) {
        for (size_t i = 0; i < COUNT(TABLE); i++) {
            if (strcmp(name, TABLE[i].name) == 0) {
                entry = &TABLE[i];
            }
        }
        REQUIRE(entry != NULL);
        entry->used = true;
        for (size_t i = 0; i < args; i++) {
            x[i] = PARSE_WORD(field[i + 1]);
        }
    }
    for (const char *digit = field[0]; *digit != 0; digit++) {
        int32_t mode = *digit - '0';
        uint32_t flags = EARLIER;
        for (int i = 0; i < 2; i++) {
            uint32_t *out = i == 0 ? &flags : NULL;
            WORD z;
            if (entry == NULL) {
                z = FN(parse)(field[1], strlen(field[1]), mode, out);
            } else if (entry->unary != NULL) {
                REQUIRE(args == 1);
                z = entry->unary(x[0], mode, out);
            } else if (entry->binary != NULL) {
                REQUIRE(args == 2);
                z = entry->binary(x[0], x[1], mode, out);
            } else {
                REQUIRE(args == 3);
                z = entry->ternary(x[0], x[1], x[2], mode, out);
            }
            CHECK_SAME(z, expected);
        }
        CHECK_SAME(flags, raised);
        if (strcmp(name, "sin") == 0) {
            EXPAND(check_sincos, N, )(x[0], mode);
        }
    }
}

static size_t EXPAND(write, N, )(const void *x, char *buf, size_t size) {
    return FN(format)(*(const WORD *)x, buf, size);
}

static void RUN(const char *name, char **field, size_t fields) {
    REQUIRE(fields >= 2);
    if (strcmp(name, "format") == 0) {
        WORD x = PARSE_WORD(field[0]);
        CHECK(strlen(field[1]) < EXPAND(NUMKIT_BID, N, _TEXT_SIZE));
        check_format(EXPAND(write, N, ), &x, field[1]);
    } else if (strcmp(name, "class") == 0) {
        CHECK(FN(class)(PARSE_WORD(field[0])) == atoi(field[1]));
    } else if (strcmp(name, "is_negative") == 0) {
        CHECK(FN(is_negative)(PARSE_WORD(field[0])) == (atoi(field[1]) != 0));
    } else if (strcmp(name, "canonical") == 0) {
        WORD x = PARSE_WORD(field[0]);
        WORD expected = PARSE_WORD(field[1]);
        WORD z = FN(canonical)(x);
        CHECK_SAME(z, expected);
        CHECK(FN(is_canonical)(x) == (memcmp(&x, &z, sizeof x) == 0));
    } else if (strcmp(name, "compare") == 0) {
        REQUIRE(fields == 6);
        WORD x = PARSE_WORD(field[0]);
        WORD y = PARSE_WORD(field[1]);
        int order = atoi(field[2]);
        uint32_t quiet = flags_field(field[3]);
        uint32_t signaling = flags_field(field[4]);
        uint32_t flags = EARLIER;
        CHECK(FN(compare)(x, y, &flags) == order);
        CHECK_SAME(flags, quiet);
        flags = EARLIER;
        CHECK(FN(compare_signaling)(x, y, &flags) == order);
        CHECK_SAME(flags, signaling);
        CHECK(FN(compare)(x, y, NULL) == order);
        CHECK(FN(compare_signaling)(x, y, NULL) == order);
        CHECK(FN(total_order)(x, y) == atoi(field[5]));
    } else {
        EXPAND(arithmetic, N, )(name, field, fields);
    }
}

/* Every function in the table needs a vector. */
static void FINISH(void) {
    for (size_t i = 0; i < COUNT(TABLE); i++) {
        if (!TABLE[i].used) {
            fprintf(stderr, "no vector for %s\n", TABLE[i].name);
            check_failures++;
        }
    }
}

#undef JOIN3
#undef EXPAND
#undef FN
#undef WORD
#undef TABLE
#undef ENTRY
#undef PARSE_WORD
#undef RUN
#undef FINISH
#undef UNARY
#undef BINARY
#undef TERNARY
#undef N
