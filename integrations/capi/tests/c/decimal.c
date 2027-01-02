/* Check the arbitrary-precision functions against a vector file. */
#include "flags.h"

typedef numkit_decimal decimal;

typedef struct {
    const char *name;
    numkit_decimal_result (*unary)(const decimal *, uint32_t, int32_t);
    numkit_decimal_result (*binary)(const decimal *, const decimal *, uint32_t, int32_t);
    numkit_decimal_result (*ternary)(const decimal *, const decimal *, const decimal *, uint32_t, int32_t);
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
    numkit_decimal_result x = numkit_decimal_parse(text, strlen(text));
    REQUIRE(x.value != NULL);
    CHECK(x.flags == 0);
    return x.value;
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

static void check_decimal(numkit_decimal_result z, const char *expected, uint32_t flags) {
    CHECK_SAME(z.flags, flags);
    check_text(z.value, expected);
}

static void check_log_gamma(numkit_decimal_log_gamma_result z, const char *expected,
                            int sign, uint32_t flags) {
    CHECK(z.sign == sign);
    CHECK_SAME(z.flags, flags);
    check_text(z.value, expected);
}

static numkit_decimal_result call(const entry *e, decimal *const *x, uint32_t precision,
                                  int32_t mode) {
    return e->unary != NULL    ? e->unary(x[0], precision, mode)
           : e->binary != NULL ? e->binary(x[0], x[1], precision, mode)
                               : e->ternary(x[0], x[1], x[2], precision, mode);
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
        numkit_comparison quiet = numkit_decimal_compare(x, y);
        numkit_comparison signaling = numkit_decimal_compare_signaling(x, y);
        CHECK(quiet.value == order && signaling.value == order);
        CHECK(quiet.flags == flags_field(field[3]));
        CHECK(signaling.flags == flags_field(field[4]));
        CHECK(numkit_decimal_total_order(x, y) == atoi(field[5]));
        numkit_decimal_free(x);
        numkit_decimal_free(y);
        return;
    }
    if (strcmp(name, "parse") == 0) {
        numkit_decimal_result x = numkit_decimal_parse(field[0], strlen(field[0]));
        check_format(format, x.value, field[1]);
        check_text(numkit_decimal_clone(x.value), field[1]);
        check_decimal(x, field[1], flags_field(field[2]));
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
        check_decimal(call(e, x, precision, *digit - '0'), field[fields - 2],
                      flags_field(field[fields - 1]));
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
    for (size_t i = 0; i < COUNT(table); i++) {
        check_decimal(call(&table[i], none, 9, 0), "NaN", invalid);
        static const uint32_t precisions[] = {0, 9, 9};
        static const int32_t modes[] = {0, -1, 10};
        for (size_t j = 0; j < COUNT(precisions); j++) {
            check_decimal(call(&table[i], ones, precisions[j], modes[j]), "NaN", context);
        }
    }
    check_log_gamma(numkit_decimal_log_gamma(one, 0, 0), "NaN", 0, context);
    check_log_gamma(numkit_decimal_log_gamma(NULL, 9, 0), "NaN", 0, invalid);
    check_decimal(numkit_decimal_add(one, NULL, 9, 0), "NaN", invalid);
    check_decimal(numkit_decimal_add(one, one, 10000001, 0), "2", 0);
#if SIZE_MAX > UINT32_MAX
    check_decimal(numkit_decimal_add(one, one, NUMKIT_MAX_PRECISION, 0), "2", 0);
#else
    check_decimal(numkit_decimal_add(one, one, NUMKIT_MAX_PRECISION, 0), "NaN", context);
#endif

    numkit_comparison q = numkit_decimal_compare(NULL, one);
    numkit_comparison r = numkit_decimal_compare_signaling(one, NULL);
    CHECK(q.value == NUMKIT_ORDER_UNORDERED && q.flags == invalid);
    CHECK(r.value == NUMKIT_ORDER_UNORDERED && r.flags == invalid);
    CHECK(numkit_decimal_compare(NULL, NULL).value == NUMKIT_ORDER_UNORDERED);
    CHECK(numkit_decimal_total_order(NULL, one) == NUMKIT_ORDER_GREATER);
    CHECK(numkit_decimal_class(NULL) == NUMKIT_CLASS_QUIET_NAN);
    CHECK(!numkit_decimal_is_negative(NULL));
    CHECK(numkit_decimal_format(NULL, NULL, 0) == 3);
    check_text(numkit_decimal_clone(NULL), "NaN");
    numkit_decimal_free(NULL);
    numkit_decimal_free(one);

    check_decimal(numkit_decimal_parse(NULL, 7), "NaN", syntax);
    check_decimal(numkit_decimal_parse("1\xff", 2), "NaN", syntax);
    check_decimal(numkit_decimal_parse("", 0), "NaN", syntax);
    check_decimal(numkit_decimal_parse("1234", 2), "12", 0);
}

static void elementary(void) {
    const uint32_t rounded = NUMKIT_STATUS_INEXACT | NUMKIT_STATUS_ROUNDED;
    const int even = NUMKIT_ROUNDING_HALF_EVEN;
    decimal *tiny = read("1e-50");
    decimal *half = read("0.5");
    decimal *one = read("1");
    decimal *two = read("2");
    decimal *three = read("3");
    check_decimal(numkit_decimal_rem(three, two, 5, even), "1", 0);
    check_decimal(numkit_decimal_rem_near(three, two, 5, even), "-1", 0);
    check_decimal(numkit_decimal_nth_root(two, 3, 5, even), "1.2599", rounded);
    check_decimal(numkit_decimal_recip_nth_root(two, 2, 5, even), "0.70711", rounded);
    check_decimal(numkit_decimal_compound(one, -2, 5, even), "0.25", 0);
    check_decimal(numkit_decimal_exp2m1(half, 5, even), "0.41421", rounded);
    check_decimal(numkit_decimal_exp10m1(half, 5, even), "2.1623", rounded);
    check_decimal(numkit_decimal_log2p1(two, 5, even), "1.5850", rounded);
    check_decimal(numkit_decimal_log10p1(one, 5, even), "0.30103", rounded);
    check_decimal(numkit_decimal_erf(one, 5, even), "0.84270", rounded);
    check_decimal(numkit_decimal_erfc(one, 5, even), "0.15730", rounded);
    check_decimal(numkit_decimal_digamma(one, 5, even), "-0.57722", rounded);
    check_decimal(numkit_decimal_ei(one, 5, even), "1.8951", rounded);
    check_decimal(numkit_decimal_dilog(half, 5, even), "0.58224", rounded);
    check_decimal(numkit_decimal_airy_ai(one, 5, even), "0.13529", rounded);
    check_decimal(numkit_decimal_bessel_j(one, 0, 5, even), "0.76520", rounded);
    check_decimal(numkit_decimal_bessel_y(one, 0, 5, even), "0.088257", rounded);
    check_decimal(numkit_decimal_pow(two, three, 5, even), "8", 0);
    check_decimal(numkit_decimal_exp(one, 5, NUMKIT_ROUNDING_FLOOR), "2.7182", rounded);
    check_decimal(numkit_decimal_log(two, 5, NUMKIT_ROUNDING_CEILING), "0.69315", rounded);
    /* Rounding exp(x) or 1+x first would lose the small correction. */
    check_decimal(numkit_decimal_expm1(tiny, 5, NUMKIT_ROUNDING_CEILING), "1.0001E-50", rounded);
    check_decimal(numkit_decimal_log1p(tiny, 5, NUMKIT_ROUNDING_FLOOR), "9.9999E-51", rounded);
    check_decimal(numkit_decimal_sin_u(one, 12, 5, even), "0.5", 0);
    check_decimal(numkit_decimal_cos_u(one, 6, 5, even), "0.5", 0);
    check_decimal(numkit_decimal_tan_u(one, 8, 5, even), "1", 0);
    check_decimal(numkit_decimal_asin_u(half, 360, 5, even), "30", 0);
    check_decimal(numkit_decimal_acos_u(half, 360, 5, even), "60", 0);
    check_decimal(numkit_decimal_atan_u(two, 360, 5, even), "63.435", rounded);
    check_decimal(numkit_decimal_atan2_u(two, one, 360, 5, even), "63.435", rounded);
    check_decimal(numkit_decimal_sin(one, 5, even), "0.84147", rounded);
    check_decimal(numkit_decimal_cos(one, 5, even), "0.54030", rounded);
    check_decimal(numkit_decimal_tan(one, 5, even), "1.5574", rounded);
    check_decimal(numkit_decimal_atan(one, 5, even), "0.78540", rounded);
    check_decimal(numkit_decimal_atan2(two, one, 5, even), "1.1071", rounded);
    check_decimal(numkit_decimal_sinh(one, 5, even), "1.1752", rounded);
    check_decimal(numkit_decimal_cosh(one, 5, even), "1.5431", rounded);
    check_decimal(numkit_decimal_tanh(one, 5, even), "0.76159", rounded);
    check_decimal(numkit_decimal_asinh(one, 5, even), "0.88137", rounded);
    check_decimal(numkit_decimal_acosh(two, 5, even), "1.3170", rounded);
    check_decimal(numkit_decimal_atanh(half, 5, even), "0.54931", rounded);
    check_decimal(numkit_decimal_gamma(half, 5, even), "1.7725", rounded);
    check_decimal(numkit_decimal_gamma(three, 5, even), "2", 0);
    decimal *negative = read("-0.5");
    check_log_gamma(numkit_decimal_log_gamma(negative, 5, even), "1.2655", -1, rounded);
    check_log_gamma(numkit_decimal_log_gamma(one, 5, even), "0", 1, 0);
    numkit_decimal_free(negative);
    check_decimal(numkit_decimal_zeta(two, 5, even), "1.6449", rounded);
    check_decimal(numkit_decimal_zeta(one, 5, even), "Infinity", NUMKIT_STATUS_DIVISION_BY_ZERO);
    decimal *neg_half = read("-1.5");
    /* Both Arb endpoints in zeta_reflection.txt round to the same 257 digits. */
    check_decimal(numkit_decimal_zeta(neg_half, 257, even),
                  "-0.02548520188983303594954298691070474546902498460097299683464549834"
                  "92493771883392785970925189475243606083956786090522338379231706922081"
                  "48022659553473361998212878157813304526444309925194731869633113553722"
                  "708551058384560061558703088094662104846353612732409181278",
                  rounded);
    numkit_decimal_free(neg_half);
    numkit_decimal_result z129 = numkit_decimal_zeta(two, 129, even);
    CHECK(z129.value != NULL && z129.flags == rounded);
    numkit_decimal_free(z129.value);
    numkit_decimal_free(tiny);
    numkit_decimal_free(half);
    numkit_decimal_free(three);
    numkit_decimal_free(two);
    numkit_decimal_free(one);
}

static void finish(void) {
    elementary();
    rules();
    for (size_t i = 0; i < COUNT(table); i++) {
        if (!table[i].used) {
            fprintf(stderr, "no vector for %s\n", table[i].name);
            check_failures++;
        }
    }
}
