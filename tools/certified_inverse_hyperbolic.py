"""Regenerate inverse hyperbolic witnesses with directed MPFR and libmpdec.

Run python3 -B tools/certified_inverse_hyperbolic.py > crates/numkit/tests/certified_inverse_hyperbolic.txt.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, Real, endpoint, lib, set_decimal, vector


def near_boundaries(op):
    # The direct function only selects a decimal on each side of a
    # target. Evaluate the inverse independently on both inputs.
    x = Real()
    lib.mpfr_init2(c.byref(x), 1024)
    try:
        with d.localcontext(prec=80):
            for target in ("0.00005", "0.01", "0.1245", "0.9995", "1.245"):
                set_decimal(x, d.Decimal(target), DOWN)
                t = endpoint(op[1:], x, DOWN)
                yield t.next_minus()
                yield t.next_plus()
    finally:
        lib.mpfr_clear(c.byref(x))


def cases(op, p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        for value in ((x,) if op == "acosh" else (x, x.copy_negate())):
            print(emin, emax, end=" ")
            vector(ctx, op, value)


if __name__ == "__main__":
    for op in ("asinh", "acosh", "atanh"):
        cases(op, 3, -2, 3, near_boundaries(op))
    for op in ("asinh", "atanh"):
        cases(op, 1, 0, 0, ["0.0001", "0.1", "0.5", "0.9", "0.99999999999"])
        with d.localcontext(prec=100):
            tie = d.Decimal("1.234565e-20")
            delta = d.Decimal(1 if op == "asinh" else -1)
            cases(op, 6, -20, 20, [
                tie, tie + delta.scaleb(-55), tie + delta.scaleb(-90),
                "1e-20", "1e-25", "1.5e-25", "3e-60",
            ])
        cases(op, 80, -6143, 6144, ["0.125", "0.5", "0.99"])
    for op in ("asinh", "acosh"):
        cases(op, 1, 0, 0, ["1.5", "10", "1e200"])
        cases(op, 16, -383, 384, ["1e31", "1e32", "1e33", "9.99e200", "1e6144"])
        cases(op, 80, -6143, 6144, ["1.5", "2", "9.99", "1e6144"])
    near = [18, 120, 500, 1000]
    cases("acosh", 16, -383, 384, ["1." + "0" * (n - 1) + "1" for n in near])
    cases("atanh", 16, -383, 384, ["0." + "9" * n for n in near])
