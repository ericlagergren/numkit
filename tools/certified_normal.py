"""Regenerate directed MPFR and libmpdec standard normal witnesses.

Run python3 -B tools/certified_normal.py > crates/numkit/tests/certified_normal.txt.
"""

import ctypes as c
import decimal as d
from contextlib import contextmanager

from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal


@contextmanager
def real(bits=1024):
    x = Real()
    lib.mpfr_init2(c.byref(x), bits)
    try:
        yield x
    finally:
        lib.mpfr_clear(c.byref(x))


def bound(op, x, direction, *, bits=1024, places=160):
    opposite = UP if direction == DOWN else DOWN
    with real(bits) as a, real(bits) as b:
        u, v = c.byref(a), c.byref(b)
        if op == "pdf":
            # exp(−x²/2) decreases in |x|. Bound the denominator
            # independently in the opposite direction.
            set_decimal(a, x.copy_abs(), opposite)
            lib.mpfr_sqr(u, u, opposite)
            lib.mpfr_div_2ui(u, u, 1, opposite)
            lib.mpfr_neg(u, u, direction)
            lib.mpfr_exp(u, u, direction)
            lib.mpfr_const_pi(v, opposite)
            lib.mpfr_mul_2ui(v, v, 1, opposite)
            lib.mpfr_sqrt(v, v, opposite)
            lib.mpfr_div(u, u, v, direction)
        else:
            # erfc is decreasing. Choose the magnitude of its argument
            # according to the sign, then halve the result.
            negative = x.is_signed() == (op == "sf")
            num, den = (direction, opposite) if negative else (opposite, direction)
            set_decimal(a, x.copy_abs(), num)
            lib.mpfr_sqrt_ui(v, 2, den)
            lib.mpfr_div(u, u, v, num)
            if negative:
                lib.mpfr_neg(u, u, opposite)
            lib.mpfr_erfc(u, u, direction)
            lib.mpfr_div_2ui(u, u, 1, direction)
        if not lib.mpfr_number_p(u) or lib.mpfr_zero_p(u):
            raise ArithmeticError((op, x))
        digits = c.create_string_buffer(places + 2)
        exponent = c.c_long()
        lib.mpfr_get_str(digits, c.byref(exponent), 10, places, u, direction)
        return d.Decimal(f"{digits.value.decode()}E{exponent.value - places}")


def cases(p, emin, emax, inputs, ops=("cdf", "sf", "pdf")):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, traps=[], clamp=1)
    for value in inputs:
        x = d.Decimal(value)
        for op in ops:
            lo, hi = (bound(op, x, r) for r in (DOWN, UP))
            fields = []
            for mode in modes:
                a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
                if lo > hi or a != b:
                    raise ArithmeticError((op, x, mode, lo, hi, a, b))
                fields.append(a)
            print(emin, emax, p, op, x, *fields)


def adjacent(op, target):
    # Locate a rounding boundary, then enclose each evaluation separately.
    with d.localcontext(prec=95):
        lo, hi = d.Decimal(0), d.Decimal(5)
        for _ in range(276):
            mid = (lo + hi) / 2
            if bound(op, mid, DOWN) > d.Decimal(target):
                lo = mid
            else:
                hi = mid
        return lo, hi


if __name__ == "__main__":
    cases(1, 0, 0, ["-1e-95", "1e-95", "-0.25", "1.5", "5"])
    for op in ("sf", "pdf"):
        for target in ("0.125", "0.1245", "0.00995", "0.00005"):
            cases(3, -2, 3, adjacent(op, target), [op])
    cases(16, -383, 384, ["0", "-0.00"], ["pdf"])
    # The argument square reaches the regime switch at k² = p+24.
    for p, k in ((12, 6), (40, 8)):
        cases(p, -95, 96, [
            f"{k-1}." + "9" * 85, str(k), f"{k}." + "0" * 85 + "1",
            str(-k), "-0.125", "1.000000000000000001", "-2.5",
            "1e-120", "-1e-120", "-13.25", "22",
        ])
    cases(80, -6143, 6144, ["0.5", "-4", "10.25", "-16.75"])
    cases(34, -6143, 6144, ["165.24", "168.2", "169", "1000"], ["sf", "pdf"])
    cases(18, -999999999, 999999999, ["-1000", "-30000"], ["cdf", "pdf"])
