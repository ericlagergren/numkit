/* Unreduced C inputs must be validated and reduced, including wide limbs. */
#include "numkit.h"
#include <assert.h>
#include <string.h>

#define CHECK_WIDTH(T, a, b, zero, bad) do {                                    \
    T##_result r = T##_reduce(a);                                               \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, a) == 0);        \
    assert(T##_reduce(bad).error == NUMKIT_ERROR_DIVISION_BY_ZERO);             \
    assert(T##_compare(a, bad) == NUMKIT_ORDER_UNORDERED);                      \
    assert(T##_compare(a, b) == NUMKIT_ORDER_GREATER);                          \
    assert(T##_div(a, zero).error == NUMKIT_ERROR_DIVISION_BY_ZERO);            \
    assert(T##_add(a, bad).error == NUMKIT_ERROR_DIVISION_BY_ZERO);             \
    r = T##_add(a, b);                                                         \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, a) > 0);         \
    r = T##_sub(r.value, a);                                                   \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, b) == 0);        \
    r = T##_mul(a, b);                                                         \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, b) < 0);         \
    r = T##_div(r.value, b);                                                   \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, a) == 0);        \
    r = T##_rem(a, b);                                                         \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, zero) > 0);      \
    r = T##_add(r.value, r.value);                                             \
    assert(r.error == NUMKIT_ERROR_NONE && T##_compare(r.value, b) == 0);        \
} while (0)

static void bounded(void) {
    const numkit_rational32 a = {6, 8}, b = {1, 2}, z = {0, 7}, bad = {1, 0};
    CHECK_WIDTH(numkit_rational32, a, b, z, bad);
    const numkit_rational32 max = {INT32_MAX, 1};
    assert(numkit_rational32_add(max, max).error == NUMKIT_ERROR_RANGE);
    const numkit_rational64 c = {6, 8}, d = {1, 2}, e = {0, 1}, f = {0, 0};
    CHECK_WIDTH(numkit_rational64, c, d, e, f);
    const numkit_rational64 min = {INT64_MIN, UINT64_C(1) << 63};
    numkit_rational64_result reduced = numkit_rational64_reduce(min);
    assert(reduced.error == NUMKIT_ERROR_NONE);
    assert(reduced.value.numerator == -1 && reduced.value.denominator == 1);

    const numkit_rational128 g = {{0, 6}, {0, 8}}, h = {{1}, {2}};
    const numkit_rational128 i = {{0}, {1}}, j = {{1}, {0}};
    CHECK_WIDTH(numkit_rational128, g, h, i, j);
    const numkit_rational256 k = {{0, 0, 0, 6}, {0, 0, 0, 8}}, l = {{1}, {2}};
    const numkit_rational256 m = {{0}, {1}}, n = {{1}, {0}};
    CHECK_WIDTH(numkit_rational256, k, l, m, n);
}

#ifdef WITH_HANDLES
static numkit_rational *read_fraction(const char *s) {
    numkit_rational_result r = numkit_rational_parse(s, strlen(s));
    assert(r.error == NUMKIT_ERROR_NONE && r.value != NULL);
    return r.value;
}

static void expect(numkit_rational_result r, const char *s) {
    char buf[128];
    size_t n = strlen(s);
    assert(r.error == NUMKIT_ERROR_NONE && r.value != NULL && n < sizeof buf);
    assert(numkit_rational_format(r.value, NULL, 0) == n);
    buf[0] = 'x';
    assert(numkit_rational_format(r.value, buf, n) == n && !buf[0]);
    assert(numkit_rational_format(r.value, buf, sizeof buf) == n);
    assert(strcmp(s, buf) == 0);
    numkit_rational_free(r.value);
}

static void handles(void) {
    numkit_rational *a = read_fraction("-6/8"), *b = read_fraction("1/2");
    numkit_rational *zero = read_fraction("0");
    assert(numkit_rational_compare(a, b) == NUMKIT_ORDER_LESS);
    assert(numkit_rational_compare(a, NULL) == NUMKIT_ORDER_UNORDERED);
    expect(numkit_rational_add(a, b), "-1/4");
    expect(numkit_rational_sub(a, b), "-5/4");
    expect(numkit_rational_mul(a, b), "-3/8");
    expect(numkit_rational_div(a, b), "-3/2");
    expect(numkit_rational_rem(a, b), "-1/4");
    numkit_rational_result err = numkit_rational_div(a, zero);
    assert(err.error == NUMKIT_ERROR_DIVISION_BY_ZERO && !err.value);
    assert(numkit_rational_add(NULL, b).error == NUMKIT_ERROR_INVALID);
    assert(numkit_rational_parse("1/0", 3).error == NUMKIT_ERROR_DIVISION_BY_ZERO);
    assert(numkit_rational_parse("1/-2", 4).error == NUMKIT_ERROR_INVALID);
    assert(numkit_rational_parse(NULL, 4).error == NUMKIT_ERROR_INVALID);
    assert(numkit_rational_parse("\xff", 1).error == NUMKIT_ERROR_INVALID);
    assert(numkit_rational_parse("1", SIZE_MAX).error == NUMKIT_ERROR_INVALID);
    numkit_rational_free(NULL);
    numkit_rational_free(a);
    numkit_rational_free(b);
    numkit_rational_free(zero);
}
#endif

int main(void) {
    bounded();
#ifdef WITH_HANDLES
    handles();
#endif
    return 0;
}
