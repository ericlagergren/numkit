"""Directed MPFR/libmpdec reference cases for native_power.rs.

Run python3 tools/native_power.py > /tmp/power.txt, then
POWER_VECTORS=/tmp/power.txt cargo test --test native_power -- --ignored
"""

import ctypes as c
import decimal as d
import random

from transcendental import DOWN, UP, Real, finish, lib, modes


def bounds(a, b):
    # The positive-base exponential is monotone in either argument when
    # the other is fixed. Thus both extrema occur at rectangle corners.
    x, y, z = Real(), Real(), Real()
    for var in (x, y, z):
        lib.mpfr_init2(c.byref(var), 1536)
    values = []
    try:
        for rx in (DOWN, UP):
            lib.mpfr_set_str(c.byref(x), a.encode(), 10, rx)
            for ry in (DOWN, UP):
                lib.mpfr_set_str(c.byref(y), b.encode(), 10, ry)
                for direction in (DOWN, UP):
                    lib.mpfr_pow(c.byref(z), c.byref(x), c.byref(y), direction)
                    assert lib.mpfr_number_p(c.byref(z))
                    digits = c.create_string_buffer(330)
                    e = c.c_long()
                    lib.mpfr_get_str(digits, c.byref(e), 10, 320, c.byref(z), direction)
                    values.append(d.Decimal(f"{digits.value.decode()}E{e.value - 320}"))
    finally:
        for var in (x, y, z):
            lib.mpfr_clear(c.byref(var))
    return min(values), max(values)


def cases(p, e):
    yield "2", "0.3"
    yield "0.75", "-5.4"
    yield "1." + "0" * (p - 2) + "1", "1e" + str(p - 1)
    yield "0." + "9" * p, "-1e" + str(p)
    for k in (e, e + p + 2):
        yield "10", f"-{k}.3"
        yield "10", f"{k}.3"
    if p == 70:
        yield "1." + "0" * 68 + "1", "-1." + "0" * 68 + "1"
        yield "1." + "0" * 67 + "32", "-0.25" + "0" * 66 + "5"
    random.seed(p)
    for _ in range(64):
        yield str(random.randint(101, 999)) + "e-2", str(random.randrange(101, 700, 10)) + "e-2"


for precision, maximum in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
    ctx = d.Context(prec=precision, Emin=1-maximum, Emax=maximum, clamp=1, traps=[])
    for a, b in cases(precision, maximum):
        lo, hi = bounds(a, b)
        fields = []
        for mode in modes:
            lower, upper = finish(ctx, mode, lo), finish(ctx, mode, hi)
            assert lower == upper, (a, b, lower, upper)
            fields.append(lower)
        print(precision, a, b, *fields)
