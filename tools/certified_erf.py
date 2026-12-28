"""Regenerate certified Gaussian witnesses with GNU MPFR and libmpdec.

Run python3 -B tools/certified_erf.py > crates/numkit/tests/certified_erf.txt.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, Real, endpoint, lib, set_decimal, vector


def cases(p, emin, emax, inputs, ops=("erf", "erfc")):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, traps=[], clamp=1)
    for x in inputs:
        for op in ops:
            print(emin, emax, end=" ")
            vector(ctx, op, d.Decimal(x))


def adjacent(op, target):
    # Locate the target approximately, then let vector() prove the
    # rounding independently on both sides, at much higher precision.
    x = Real()
    lib.mpfr_init2(c.byref(x), 512)
    try:
        with d.localcontext(prec=95):
            lo, hi = d.Decimal(0), d.Decimal(4)
            for _ in range(276):
                mid = (lo + hi) / 2
                set_decimal(x, mid, DOWN)
                if (endpoint(op, x, DOWN) < d.Decimal(target)) == (op == "erf"):
                    lo = mid
                else:
                    hi = mid
            return lo, hi
    finally:
        lib.mpfr_clear(c.byref(x))


if __name__ == "__main__":
    cases(1, 0, 0, ["-0.5", "0.25", "1.25", "-2", "4"])
    for op in ("erf", "erfc"):
        for target in ("0.125", "0.1245", "0.00995", "0.00005"):
            cases(3, -2, 3, adjacent(op, target), [op])
    # At w=p+24 the series switches to the fraction at x=4 and x=6.
    for p, k in ((8, 4), (48, 6)):
        cases(p, -95, 96, [
            f"{k-1}." + "9" * 80, str(k), f"{k}." + "0" * 80 + "1",
            str(-k), "-0.125", "0.875", "-1.0000000000000000001",
            "1e-120", "-1e-120", "10.5", "-17",
        ])
    cases(16, -383, 384, [
        "0.000003", "-1.25", "1.75", "-3.5", "5", "-5.2", "12.75",
    ])
    cases(80, -6143, 6144, ["0.5", "-2.5", "7.4", "8", "9.99", "14"])
    cases(34, -6143, 6144, ["99.1", "119", "120", "1000"], ["erfc"])
    cases(20, -999999999, 999999999, ["1000", "20000"], ["erfc"])
    cases(20, -999999999, 999999999, ["-1e-100000", "2e-100000"], ["erf"])
