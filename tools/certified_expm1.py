"""Enclose expm1 with MPFR and require libmpdec agreement in all ten modes.

Run python3 tools/certified_expm1.py > crates/numkit/tests/certified_expm1.txt.
"""

import decimal as d

from transcendental import vector


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in inputs:
        print(emin, emax, end=" ")
        vector(ctx, "expm1", d.Decimal(x))


def straddle(y):
    # Pick neighbors of the inverse image. The independent forward
    # check uses MPFR expm1 directly and never subtracts two near equals.
    with d.localcontext(prec=90):
        x = (1 + d.Decimal(y)).ln()
        return x.next_minus(), x.next_plus()


if __name__ == "__main__":
    cases(1, 0, 0, [
        "-1e-12", "1e-12", "-1", "1", "-6", "-300",
        *straddle("-0.5"), *straddle("0.5"), *straddle("9.5"),
    ])
    cases(3, -2, 3, [
        *straddle("1.245"), *straddle("-0.9995"), *straddle("1.05"),
        *straddle("0.01"), *straddle("-0.01"), *straddle("0.00005"),
        *straddle("-0.00005"), *straddle("9995"), "6", "-6", "11", "-12",
    ])
    with d.localcontext(prec=100):
        for y in (d.Decimal("1.245e-24"), d.Decimal("-1.245e-24")):
            cases(3, -99, 99, [y, y - y*y/4, y - y*y, *straddle(y)])
    cases(3, -20, 20, [
        "1e-20", "-1e-20", "1e-21", "-1e-21", "5e-23", "-5e-23",
        "1.2345e-12", "-1.2345e-12", "1.234500e-12", "-1.234500e-12",
        "1.244999e-12", "-1.244999e-12", "1.245001e-12", "-1.245001e-12",
    ])
    cases(7, -95, 96, ["-220", "223", "224", "-233", "0.1", "-0.1"])
    cases(34, -6143, 6144, [
        "14148", "-1", "1", "17.3125", "-17.3125", "1e-35", "-1e-35",
    ])
    cases(100, -999999, 999999, ["0.0625", "20", "-99", "1234567"])
