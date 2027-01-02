"""Emit logarithm bounds and the lower/upper choice for each rounding mode.

Use the libmpfr6 ABI and the independent decimal rounding from transcendental.py.
Only inexact test cases belong here. Exact logarithms are tested in Rust.
"""

from contextlib import contextmanager
import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


@contextmanager
def real():
    value = Real()
    lib.mpfr_init2(c.byref(value), 1536)
    try:
        yield c.byref(value)
    finally:
        lib.mpfr_clear(c.byref(value))


def bound(x, b, rx, rb, direction):
    with real() as a, real() as base, real() as z:
        for out, value, mode in [(a, x, rx), (base, b, rb)]:
            assert lib.mpfr_set_str(out, value.encode(), 10, mode) == 0
            lib.mpfr_log(out, out, mode)
        lib.mpfr_div(z, a, base, direction)
        assert lib.mpfr_number_p(z)
        raw = c.create_string_buffer(250)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 240, z, direction)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 240}")


def vector(ctx, x, base):
    # ln increases on the whole positive domain. Evaluate every corner of
    # the quotient rectangle to handle either sign of each logarithm.
    def corners(mode):
        return [bound(x, base, u, v, mode) for u in (DOWN, UP) for v in (DOWN, UP)]

    lo, hi = min(corners(DOWN)), max(corners(UP))
    expected = []
    for mode in modes:
        a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
        assert a == b and a.endswith(":288"), (x, base, mode, a, b)
        expected.append(a.split(":")[0])
    lower, upper = expected[7:9]
    assert lower != upper and set(expected) == {lower, upper}
    choices = "".join("L" if z == lower else "U" for z in expected)
    print(ctx.prec, x, base, lower, upper, choices)


def cases():
    for p, emax in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        ctx = d.Context(prec=p, Emin=1-emax, Emax=emax, clamp=1, traps=[])
        above = "1." + "0" * (p - 2) + "1"
        below = "0." + "9" * p
        tiny = f"1E{2-emax-p}"
        huge = "9." + "9" * (p - 1) + f"E{emax}"
        for x, b in [
            ("2", "3"), ("3", "2"), ("8", "7"), ("0.3", "0.4"),
            ("0.5", "7"), ("11", "0.7"), ("0.25", "0.125"),
            ("3", "9." + "0" * (p - 2) + "1"),
            ("3", "8." + "9" * (p - 1)),
            (above, below), (below, above),
            (above, "1." + "0" * (p - 2) + "2"),
            (below, "0." + "9" * (p - 1) + "8"),
            (tiny, above), (huge, below), (above, huge), (below, tiny),
            (tiny, huge), (huge, tiny), ("0.9", "0.09"),
        ]:
            vector(ctx, x, b)


if __name__ == "__main__":
    cases()
