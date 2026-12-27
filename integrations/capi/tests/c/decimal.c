/* Check the arbitrary-precision functions against a vector file. */
#include "flags.h"

typedef numkit_decimal decimal;

typedef struct {
    const char *name;
    decimal *(*unary)(const decimal *, uint32_t, int32_t, uint32_t *);
    decimal *(*binary)(const decimal *, const decimal *, uint32_t, int32_t, uint32_t *);
    decimal *(*ternary)(const decimal *, const decimal *, const decimal *, uint32_t, int32_t,
                        uint32_t *);
    bool used;
} entry;

static entry table[] = {
    {"round", numkit_decimal_round, NULL, NULL, false},
    {"sqrt", numkit_decimal_sqrt, NULL, NULL, false},
    {"add", NULL, numkit_decimal_add, NULL, false},
    {"sub", NULL, numkit_decimal_sub, NULL, false},
    {"mul", NULL, numkit_decimal_mul, NULL, false},
    {"div", NULL, numkit_decimal_div, NULL, false},
    {"quantize", NULL, numkit_decimal_quantize, NULL, false},
    {"fma", NULL, NULL, numkit_decimal_fma, false},
};

static decimal *read(const char *text) {
    uint32_t flags = 0;
    decimal *x = numkit_decimal_parse(text, strlen(text), &flags);
    REQUIRE(x != NULL);
    CHECK(flags == 0);
    return x;
}

static size_t format(const void *x, char *buf, size_t size) {
    return numkit_decimal_format((const decimal *)x, buf, size);
}

/* Compare the text, then release the value. */
static void check_text(decimal *x, const char *expected) {
    char buf[1024];
    REQUIRE(x != NULL);
    CHECK(numkit_decimal_format(x, buf, sizeof buf) == strlen(expected));
    CHECK(strcmp(buf, expected) == 0);
    numkit_decimal_free(x);
}

static decimal *call(const entry *e, decimal *const *x, uint32_t precision, int32_t mode,
                     uint32_t *flags) {
    return e->unary != NULL    ? e->unary(x[0], precision, mode, flags)
           : e->binary != NULL ? e->binary(x[0], x[1], precision, mode, flags)
                               : e->ternary(x[0], x[1], x[2], precision, mode, flags);
}

static void run(const char *name, char **field, size_t fields) {
    REQUIRE(strncmp(name, "decimal_", 8) == 0);
    name += 8;
    REQUIRE(fields >= 3);
    if (strcmp(name, "class") == 0) {
        decimal *x = read(field[0]);
        CHECK(numkit_decimal_class(x) == atoi(field[1]));
        CHECK(numkit_decimal_is_negative(x) == (atoi(field[2]) != 0));
        numkit_decimal_free(x);
        return;
    }
    if (strcmp(name, "compare") == 0) {
        REQUIRE(fields == 6);
        decimal *x = read(field[0]);
        decimal *y = read(field[1]);
        int order = atoi(field[2]);
        uint32_t flags = EARLIER;
        CHECK(numkit_decimal_compare(x, y, &flags) == order);
        uint32_t raised = flags_field(field[3]);
        CHECK_SAME(flags, raised);
        flags = EARLIER;
        CHECK(numkit_decimal_compare_signaling(x, y, &flags) == order);
        raised = flags_field(field[4]);
        CHECK_SAME(flags, raised);
        CHECK(numkit_decimal_total_order(x, y) == atoi(field[5]));
        numkit_decimal_free(x);
        numkit_decimal_free(y);
        return;
    }
    if (strcmp(name, "parse") == 0) {
        uint32_t flags = EARLIER;
        decimal *x = numkit_decimal_parse(field[0], strlen(field[0]), &flags);
        uint32_t raised = flags_field(field[2]);
        CHECK_SAME(flags, raised);
        check_format(format, x, field[1]);
        check_text(numkit_decimal_clone(x), field[1]);
        check_text(x, field[1]);
        return;
    }
    entry *e = NULL;
    for (size_t i = 0; i < COUNT(table); i++) {
        if (strcmp(name, table[i].name) == 0) {
            e = &table[i];
            e->used = true;
        }
    }
    REQUIRE(e != NULL && fields >= 5);
    uint32_t precision = (uint32_t)strtoul(field[0], NULL, 10);
    size_t args = e->unary != NULL ? 1 : e->binary != NULL ? 2 : 3;
    REQUIRE(fields == args + 4);
    decimal *x[3] = {NULL, NULL, NULL};
    for (size_t i = 0; i < args; i++) {
        x[i] = read(field[i + 2]);
    }
    for (const char *digit = field[1]; *digit != 0; digit++) {
        uint32_t flags = EARLIER;
        check_text(call(e, x, precision, *digit - '0', &flags), field[fields - 2]);
        uint32_t raised = flags_field(field[fields - 1]);
        CHECK_SAME(flags, raised);
        check_text(call(e, x, precision, *digit - '0', NULL), field[fields - 2]);
    }
    for (size_t i = 0; i < args; i++) {
        numkit_decimal_free(x[i]);
    }
}

/* Bad arguments give a NaN that the caller owns like any other result. */
static void rules(void) {
    const uint32_t invalid = NUMKIT_STATUS_INVALID_OPERATION;
    const uint32_t context = NUMKIT_STATUS_INVALID_CONTEXT | invalid;
    const uint32_t syntax = NUMKIT_STATUS_CONVERSION_SYNTAX | invalid;
    decimal *one = read("1");
    decimal *none[3] = {NULL, NULL, NULL};
    decimal *ones[3] = {one, one, one};
    uint32_t flags;
    for (size_t i = 0; i < COUNT(table); i++) {
        flags = 0;
        check_text(call(&table[i], none, 9, 0, &flags), "NaN");
        CHECK(flags == invalid);
        for (size_t j = 0; j < 4; j++) {
            static const uint32_t precisions[] = {0, NUMKIT_MAX_PRECISION + 1, 9, 9};
            static const int32_t modes[] = {0, 0, -1, 10};
            flags = 0;
            check_text(call(&table[i], ones, precisions[j], modes[j], &flags), "NaN");
            CHECK(flags == context);
        }
    }
    flags = 0;
    check_text(numkit_decimal_add(one, NULL, 9, 0, &flags), "NaN");
    CHECK(flags == invalid);
    flags = 0;
    check_text(numkit_decimal_add(one, one, NUMKIT_MAX_PRECISION, 0, &flags), "2");
    CHECK(flags == 0);

    CHECK(numkit_decimal_compare(NULL, one, &flags) == NUMKIT_ORDER_UNORDERED);
    CHECK(flags == invalid);
    flags = 0;
    CHECK(numkit_decimal_compare_signaling(one, NULL, &flags) == NUMKIT_ORDER_UNORDERED);
    CHECK(flags == invalid);
    CHECK(numkit_decimal_compare(NULL, NULL, NULL) == NUMKIT_ORDER_UNORDERED);
    CHECK(numkit_decimal_total_order(NULL, one) == NUMKIT_ORDER_GREATER);
    CHECK(numkit_decimal_class(NULL) == NUMKIT_CLASS_QUIET_NAN);
    CHECK(!numkit_decimal_is_negative(NULL));
    CHECK(numkit_decimal_format(NULL, NULL, 0) == 3);
    check_text(numkit_decimal_clone(NULL), "NaN");
    numkit_decimal_free(NULL);
    numkit_decimal_free(one);

    flags = 0;
    check_text(numkit_decimal_parse(NULL, 7, &flags), "NaN");
    CHECK(flags == syntax);
    flags = 0;
    check_text(numkit_decimal_parse("1\xff", 2, &flags), "NaN");
    CHECK(flags == syntax);
    check_text(numkit_decimal_parse("", 0, NULL), "NaN");
    check_text(numkit_decimal_parse("1234", 2, NULL), "12");
}

static void finish(void) {
    rules();
    for (size_t i = 0; i < COUNT(table); i++) {
        if (!table[i].used) {
            fprintf(stderr, "no vector for %s\n", table[i].name);
            check_failures++;
        }
    }
}
