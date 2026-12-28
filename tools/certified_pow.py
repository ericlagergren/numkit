"""Regenerate decimal power witnesses with directed GNU MPFR and libmpdec.

Run python3 -B tools/certified_pow.py > crates/numkit/tests/certified_pow.txt.
"""

import ctypes as c
import decimal as d
from contextlib import contextmanager

from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal


@contextmanager
def real():
    x = Real()
    lib.mpfr_init2(c.byref(x), 2048)
    try:
        yield x
    finally:
        lib.mpfr_clear(c.byref(x))


def bound(x, y, direction):
    with real() as z:
        lib.mpfr_pow(c.byref(z), c.byref(x), c.byref(y), direction)
        if not lib.mpfr_number_p(c.byref(z)) or lib.mpfr_zero_p(c.byref(z)):
            raise ArithmeticError("nonfinite or zero MPFR result")
        raw = c.create_string_buffer(230)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 220, c.byref(z), direction)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 220}")


def enclose(x, y):
    # For x > 0, each of the maps with one operand fixed is monotone.
    # For x < 0 we require an exact integer exponent and vary only x.
    values = []
    with real() as a, real() as b, real() as other:
        set_decimal(other, y, UP)
        for dx in (DOWN, UP):
            set_decimal(a, x, dx)
            for dy in (DOWN, UP):
                set_decimal(b, y, dy)
                if x < 0 and (not lib.mpfr_equal_p(c.byref(b), c.byref(other))
                              or not lib.mpfr_integer_p(c.byref(b))):
                    raise ArithmeticError((x, y))
                values.extend(bound(a, b, r) for r in (DOWN, UP))
    return min(values), max(values)


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for base, exponent in inputs:
        x, y = d.Decimal(base), d.Decimal(exponent)
        lo, hi = enclose(x, y)
        fields = []
        for mode in modes:
            a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if a != b:
                raise ArithmeticError((x, y, mode, a, b))
            fields.append(a)
        print(emin, emax, p, x, y, *fields)


def near_boundaries():
    # Select adjacent finite exponents around a potential rounding
    # boundary, then enclose the power itself by MPFR.
    with d.localcontext(prec=95):
        for base in ("0.75", "17"):
            x = d.Decimal(base)
            for target in ("1.245", "0.9995", "0.01", "0.00005", "9995"):
                y = d.Decimal(target).ln() / x.ln()
                yield x, y.next_minus()
                yield x, y.next_plus()


if __name__ == "__main__":
    cases(1, 0, 0, [
        ("0.25", "0.3"), ("0.9", "-0.101"), ("1.01", "1.01"),
        ("-2", "5"), ("-2", "-5"), ("101", "0.5"), ("0.25", "-2.501"),
    ])
    cases(3, -2, 3, near_boundaries())
    cases(7, -95, 96, [
        ("2", "0.3"), ("0.2", "-2.5"), ("0.001", "-0.3"),
        ("1.5", "0.9999999999999999999"), ("2", "0.0001"),
        ("27", "0.666666667"), ("-3.05", "31"), ("-3.05", "-31"),
        ("-2", "323"), ("-2", "-343"), ("0.1", "96.01"),
        ("0.1", "-96.01"), ("-1.01", "10001"), ("-1.01", "-10001"),
    ])
    cases(16, -383, 384, [
        ("1." + "0" * 94 + "1", "1e95"), ("0." + "9" * 95, "-1e95"),
        ("-1." + "0" * 94 + "1", "1" + "0" * 94 + "1"),
        ("1.00000000000000000003", "-1000000000000000000.75"),
        ("1.00000000000000000003", "-1.00000000000000000003"),
        ("9e-200", "-0.00000000000000000031"), ("7.1", "3e-85"),
        ("0.999", "1e-100"), ("10", "0.12345678901234567890123"),
        ("2", "-3.1415926535897932384626433832795028841971693993751"),
    ])
    cases(80, -6143, 6144, [
        ("1.25", "1001.125"), ("-0.5", "1001"), ("-0.5", "-1001"),
        ("9.99e310", "0.25"), ("0.5", "1.000000000000000000003"),
        ("0.125", "-7.500000000000000000004"),
    ])
