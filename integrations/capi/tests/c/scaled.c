/* Check the fixed-point functions against a vector file. */
#include "vectors.h"

/* Arguments after the decimals: none, a mode, a scale or both. */
typedef numkit_scaled128 decimal;
typedef numkit_error (*one)(decimal, decimal *);
typedef numkit_error (*two)(decimal, decimal, decimal *);
typedef numkit_error (*two_mode)(decimal, decimal, int32_t, decimal *);
typedef numkit_error (*one_scale)(decimal, int32_t, decimal *);
typedef numkit_error (*one_both)(decimal, int32_t, int32_t, decimal *);
typedef numkit_error (*two_both)(decimal, decimal, int32_t, int32_t, decimal *);
typedef numkit_error (*three_both)(decimal, decimal, decimal, int32_t, int32_t, decimal *);

typedef struct {
    const char *name;
    one f1;
    two f2;
    two_mode f2m;
    one_scale f1s;
    one_both f1sm;
    two_both f2sm;
    three_both f3sm;
    bool used;
} entry;

static entry table[] = {
    {"neg", numkit_scaled128_neg, NULL, NULL, NULL, NULL, NULL, NULL, false},
    {"add", NULL, numkit_scaled128_add, NULL, NULL, NULL, NULL, NULL, false},
    {"sub", NULL, numkit_scaled128_sub, NULL, NULL, NULL, NULL, NULL, false},
    {"mul_exact", NULL, numkit_scaled128_mul_exact, NULL, NULL, NULL, NULL, NULL, false},
    {"div_exact", NULL, numkit_scaled128_div_exact, NULL, NULL, NULL, NULL, NULL, false},
    {"rem", NULL, numkit_scaled128_rem, NULL, NULL, NULL, NULL, NULL, false},
    {"mul", NULL, NULL, numkit_scaled128_mul, NULL, NULL, NULL, NULL, false},
    {"div", NULL, NULL, numkit_scaled128_div, NULL, NULL, NULL, NULL, false},
    {"rescale_exact", NULL, NULL, NULL, numkit_scaled128_rescale_exact, NULL, NULL, NULL, false},
    {"rescale", NULL, NULL, NULL, NULL, numkit_scaled128_rescale, NULL, NULL, false},
    {"div_to", NULL, NULL, NULL, NULL, NULL, numkit_scaled128_div_to, NULL, false},
    {"mul_div_to", NULL, NULL, NULL, NULL, NULL, NULL, numkit_scaled128_mul_div_to, false},
};

/* Thirty-two digits of the coefficient, a colon and the scale. */
static decimal read(const char *text) {
    decimal x;
    REQUIRE(strlen(text) > 33 && text[32] == ':');
    /* Whatever the member holds must not matter. */
    x.reserved = 0xdeadbeef;
    x.hi = hex(text, 16);
    x.lo = hex(text + 16, 16);
    x.scale = (int32_t)strtol(text + 33, NULL, 10);
    return x;
}

static numkit_error call(const entry *e, const decimal *x, int32_t scale, int32_t mode,
                         decimal *out) {
    return e->f1 != NULL     ? e->f1(x[0], out)
           : e->f2 != NULL   ? e->f2(x[0], x[1], out)
           : e->f2m != NULL  ? e->f2m(x[0], x[1], mode, out)
           : e->f1s != NULL  ? e->f1s(x[0], scale, out)
           : e->f1sm != NULL ? e->f1sm(x[0], scale, mode, out)
           : e->f2sm != NULL ? e->f2sm(x[0], x[1], scale, mode, out)
                             : e->f3sm(x[0], x[1], x[2], scale, mode, out);
}

/* An error leaves the destination alone. */
static void check_result_of(numkit_error error, const decimal *z, const char *code,
                            const char *text) {
    int expected = atoi(code);
    decimal want;
    CHECK(error == expected);
    if (expected == NUMKIT_ERROR_NONE) {
        want = read(text);
        want.reserved = 0;
    } else {
        memset(&want, 0xa5, sizeof want);
    }
    check_same(z, &want, sizeof want, __FILE__, __LINE__);
}

static size_t format(const void *x, char *buf, size_t size) {
    return numkit_scaled128_format(*(const decimal *)x, buf, size);
}

/* Fields are the modes, or a dash without rounding, the operands, a scale if
 * the function takes one, the error and the result. */
static void run(const char *name, char **field, size_t fields) {
    REQUIRE(strncmp(name, "scaled128_", 10) == 0);
    name += 10;
    decimal z;
    memset(&z, 0xa5, sizeof z);
    if (strcmp(name, "format") == 0) {
        decimal x = read(field[0]);
        CHECK(strlen(field[1]) < NUMKIT_SCALED128_TEXT_SIZE);
        check_format(format, &x, field[1]);
        return;
    }
    if (strcmp(name, "compare") == 0) {
        REQUIRE(fields == 3);
        CHECK(numkit_scaled128_compare(read(field[0]), read(field[1])) == atoi(field[2]));
        return;
    }
    REQUIRE(fields >= 4);
    const char *code = field[fields - 2];
    const char *text = field[fields - 1];
    if (strcmp(name, "parse_exact") == 0) {
        numkit_error error = numkit_scaled128_parse_exact(field[1], strlen(field[1]), &z);
        check_result_of(error, &z, code, text);
        return;
    }
    entry *e = NULL;
    for (size_t i = 0; i < COUNT(table); i++) {
        if (strcmp(name, table[i].name) == 0) {
            e = &table[i];
            e->used = true;
        }
    }
    decimal x[3];
    int32_t scale = 0;
    memset(x, 0, sizeof x);
    if (e != NULL) {
        size_t args = fields - 3;
        if (strchr(field[args], ':') == NULL) {
            scale = (int32_t)strtol(field[args], NULL, 10);
            args--;
        }
        REQUIRE(args <= COUNT(x));
        for (size_t i = 0; i < args; i++) {
            x[i] = read(field[i + 1]);
        }
    } else {
        REQUIRE(strcmp(name, "parse") == 0);
    }
    for (const char *digit = field[0]; *digit != 0; digit++) {
        int32_t mode = *digit - '0';
        memset(&z, 0xa5, sizeof z);
        numkit_error error =
            e == NULL ? numkit_scaled128_parse(field[1], strlen(field[1]), mode, &z)
                      : call(e, x, scale, mode, &z);
        check_result_of(error, &z, code, text);
    }
}

static void finish(void) {
    for (size_t i = 0; i < COUNT(table); i++) {
        if (!table[i].used) {
            fprintf(stderr, "no vector for %s\n", table[i].name);
            check_failures++;
        }
    }
}
