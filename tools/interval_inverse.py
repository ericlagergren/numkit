"""Regenerate interval_inverse.txt with the libmpfr6 directed endpoint helper.

Sample a dyadic grid including zero extrema and both lips of a crossed cut.
Every input fits exactly in the binary and decimal working formats.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, endpoint, lib


def grid(a, b):
    yield a
    yield b
    lo, hi = d.Decimal(a), d.Decimal(b)
    if lo < 0 < hi:
        yield "-0"
        yield "0"
    if lo < hi:
        for i in range(1, 8):
            yield str(lo + i * (hi - lo) / 8)


def bounds(op, y):
    value = Real()
    lib.mpfr_init2(c.byref(value), 1024)
    try:
        if lib.mpfr_set_str(c.byref(value), y.encode(), 10, DOWN):
            raise ValueError(y)
        return endpoint(op, value, DOWN), endpoint(op, value, UP)
    finally:
        lib.mpfr_clear(c.byref(value))


def check(values, extreme, mode):
    # Both sides of the MPFR interval must select the same word. Retain
    # one 80-digit decimal endpoint for all five destination precisions.
    lo, hi = [extreme(column) for column in zip(*values)]
    ref = lo if mode == d.ROUND_FLOOR else hi
    ref = d.Context(prec=80, rounding=mode).create_decimal(ref)
    for p in (7, 16, 25, 34, 70):
        rounded = d.Context(prec=p, rounding=mode).create_decimal
        assert rounded(lo) == rounded(hi) == rounded(ref)
    return ref


def cases():
    for op in ("asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh", "atanh"):
        yield op, "-0.5", "0.75", "-", "-"
    yield "asin", "-1", "1", "-", "-"
    yield "acos", "-1", "1", "-", "-"
    yield "acosh", "1", "3", "-", "-"
    yield "cosh", "-4", "-2", "-", "-"
    yield "cosh", "1", "3", "-", "-"
    for y, x in [
        (("-1", "2"), ("1", "3")),
        (("1", "3"), ("-2", "4")),
        (("-3", "-1"), ("-2", "4")),
        (("-1", "2"), ("-3", "-1")),
        (("-2", "-0"), ("-3", "-1")),
        (("0", "2"), ("-3", "-1")),
        (("1", "1"), ("0", "0")),
    ]:
        yield "atan2", *y, *x


if __name__ == "__main__":
    for op, a, b, c0, c1 in cases():
        ops = [op + "/" + x for x in grid(c0, c1)] if op == "atan2" else [op]
        points = [bounds(f, y) for f in ops for y in grid(a, b)]
        print(op, a, b, c0, c1, check(points, min, d.ROUND_FLOOR),
              check(points, max, d.ROUND_CEILING))
