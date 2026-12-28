"""Regenerate certified_turn.txt with GNU MPFR 4.2 and libmpdec."""

import ctypes as c
import decimal as d

from transcendental import DOWN, Real, endpoint, lib, set_decimal, vector


def near_midpoints():
    # Inverse functions choose probes only. The forward proof below uses
    # each exact decimal independently, including its final digit.
    x = Real()
    lib.mpfr_init2(c.byref(x), 1024)
    try:
        with d.localcontext(prec=58):
            for op in ("asinpi", "acospi", "atanpi"):
                for target in ("0.1245", "0.00995", "0.00005"):
                    set_decimal(x, d.Decimal(target), DOWN)
                    center = endpoint(op, x, DOWN)
                    yield center.next_minus()
                    yield center.next_plus()
    finally:
        lib.mpfr_clear(c.byref(x))


def cases(p, emin, emax, inputs, functions=("sinpi", "cospi", "tanpi")):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        # The two 22000-bit MPFR endpoints are in the same open
        # half-integer interval. All three functions are monotone
        # there. Check that the distance to either end exceeds the
        # absolute error from loading x (< |x| * 2^-21998).
        with d.localcontext(prec=1600):
            h = (2 * x).to_integral_value()
            if abs(2 * x - h) <= abs(x) * d.Decimal("1e-6600"):
                raise ArithmeticError(x)
        for value in (x, x.copy_negate()):
            for op in functions:
                print(emin, emax, end=" ")
                vector(ctx, op, value)


if __name__ == "__main__":
    cases(1, 0, 0, ["0.1", "0.4", "0.55", "0.8", "1.25", "1.75"])
    cases(3, -2, 2, near_midpoints())
    with d.localcontext(prec=61):
        around = [d.Decimal(1) / k for k in (3, 6)]
        around += list(map(d.Decimal, ("0.25", "0.5", "0.75", "1", "1.5", "2")))
        cases(16, -383, 384, [
            *(x.next_minus() for x in around),
            *(x.next_plus() for x in around),
            "0.49999999999999999999999", "1.00000000000000000000000001",
        ])
    cases(7, -95, 96, ["1e-96", "1e-101", "1e-102"], ("sinpi", "tanpi"))
    cases(50, -6143, 6144, [
        "9" * 1000 + ".07193",
        "8" * 1000 + ".5000000000000000000000000000000000000000001",
    ])
