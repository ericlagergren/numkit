"""Regenerate certified shifted powers with GNU MPFR 4.2 and libmpdec.

Run python3 -B tools/certified_shifted_powers.py >
    crates/numkit/tests/certified_shifted_powers.txt.
"""

import decimal as d

from transcendental import vector


def cases(p, emin, emax, inputs, ops=("exp2m1", "exp10m1")):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in inputs:
        for op in ops:
            print(emin, emax, end=" ")
            vector(ctx, op, d.Decimal(x))


def nearby(base, targets):
    # Form inputs near preimages, then let MPFR independently
    # enclose the forward function at each exact Decimal input.
    for y in targets:
        with d.localcontext(prec=200):
            x = (1 + d.Decimal(y)).ln() / d.Decimal(base).ln()
        with d.localcontext(prec=82):
            yield (+x).next_minus()
            yield (+x).next_plus()


if __name__ == "__main__":
    cases(1, 0, 0, ["-0.85", "-0.2", "0.125", "0.95", "1.123"])
    for base in (2, 10):
        targets = ("0.125", "-0.1245", "0.00995", "-0.00005", "0.00005", "999.5")
        cases(3, -2, 2, nearby(base, targets), [f"exp{base}m1"])
        cases(2, -95, 96, nearby(base, ("1.25e-70", "-1.25e-70")), [f"exp{base}m1"])
    with d.localcontext(prec=88):
        for x in map(d.Decimal, ("3", "13", "-3", "-5")):
            cases(8, -95, 96, [x.next_minus(), x.next_plus()])
    cases(7, -95, 96, [
        "1e-27", "1e-25", "-1e-23", "1e-99", "-1e-100",
        "1.1e-101", "-100.01", "315.2749",
    ])
    cases(16, -383, 384, [
        "-1e-397", "1e-398", "0.019", "-0.723", "76.321",
        "384.79", "1278.05",
    ])
    cases(70, -6143, 6144, ["-0.34567", "0.12345", "1056.004", "-1.1e-3350"])
    cases(19, -999999999, 999999999, ["1e-100000", "-3.9e-100000", "1000000.5"])
