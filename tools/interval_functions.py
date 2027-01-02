"""Regenerate interval_functions.txt with directed MPFR and exact powers.

Sample every interval on a grid, including both signs of zero, and require
one selection of the extrema for all destination precisions. A decimal
input is enclosed in binary first, so its image is an interval as well.
"""

import ctypes as c
import decimal as d

from interval_inverse import check, grid
from transcendental import DOWN, UP, Real, endpoint, lib, set_decimal


def power(y, n):
    """Exact integer power, with one directed division for a negative one."""
    exact = d.Context(prec=2000, traps=[d.Inexact])
    z = exact.power(d.Decimal(y), abs(n))
    if n > 0:
        return z, z
    return tuple(d.Context(prec=160, rounding=mode).divide(1, z)
                 for mode in (d.ROUND_FLOOR, d.ROUND_CEILING))


def bounds(op, n, y):
    """Outward bounds of the function at one decimal."""
    if 0 < abs(n) <= 100:
        return power(y, n)
    values = []
    for side in (DOWN, UP):
        x, z = Real(), Real()
        lib.mpfr_init2(c.byref(x), 1024)
        lib.mpfr_init2(c.byref(z), 1024)
        try:
            set_decimal(x, y, side)
            if op != "powi":
                values += [endpoint(op, x, DOWN), endpoint(op, x, UP)]
                continue
            # Convert to decimal by an exact negation, rounding outward.
            lib.mpfr_pow_si(c.byref(z), c.byref(x), c.c_long(n), DOWN)
            values.append(endpoint("neg", z, UP).copy_negate())
            lib.mpfr_pow_si(c.byref(z), c.byref(x), c.c_long(n), UP)
            values.append(endpoint("neg", z, DOWN).copy_negate())
        finally:
            lib.mpfr_clear(c.byref(x))
            lib.mpfr_clear(c.byref(z))
    # Each function is monotone across the enclosure of the input.
    return min(values), max(values)


def cases():
    for op in ("exp2", "expm1"):
        for y in [("-3", "5"), ("-0.5", "0.75"), ("-7.3", "-0.1"), ("0", "0.001"),
                  ("1E-20", "3E-20"), ("-150.7", "33.3")]:
            yield op, 0, *y
    for y in [("-3.5", "5"), ("-0.5", "0.75"), ("-7.3", "-0.1"), ("0", "0.001"),
              ("1E-20", "3E-20"), ("-150.7", "33.3"), ("-100.01", "-99.99")]:
        yield "exp10", 0, *y
    for op in ("log2", "log10"):
        for y in [("0.25", "8"), ("0.3", "0.7"), ("1", "1.000001"), ("0.999999", "1"),
                  ("3E-80", "9.99E+80"), ("1.7", "100.1")]:
            yield op, 0, *y
    for y in [("-0.5", "0.75"), ("-0.999999", "0"), ("1E-20", "3E-20"),
              ("-1E-9", "1E+30"), ("2.5", "9.9")]:
        yield "log1p", 0, *y
    for y in [("-8", "27"), ("-2", "3"), ("0.0011", "0.5"), ("-1E-40", "-3E-41"), ("7", "9E+50")]:
        yield "cbrt", 0, *y
    for n, *y in [
        (1, "-1.5", "0.7"), (2, "-1.5", "0.7"), (2, "-3", "-1.1"), (3, "-1.5", "0.7"),
        (4, "0.3", "1.3"), (17, "-1.234567", "1.1"), (100, "-1.25", "1.5"),
        (-1, "3", "7"), (-1, "-7", "-3"), (-2, "-7", "-3"), (-3, "0.3", "1.7"), (-5, "-1.3", "-0.6"),
        # Too many digits for the exponent in a seven-digit word.
        (10_000_001, "0.999999", "1.000001"), (-10_000_001, "0.999999", "1.000001"),
        (20_000_002, "-1.000001", "-0.999999"), (-10_000_001, "-1.000001", "-0.999999"),
        (2**31 - 1, "0.99999999", "1"),
    ]:
        yield "powi", n, *y


if __name__ == "__main__":
    for op, n, a, b in cases():
        points = [bounds(op, n, y) for y in grid(a, b)]
        print(op, n, a, b, check(points, min, d.ROUND_FLOOR),
              check(points, max, d.ROUND_CEILING))
