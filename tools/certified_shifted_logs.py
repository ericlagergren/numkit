"""Regenerate certified shifted logarithms with GNU MPFR 4.2 and libmpdec.

Run python3 -B tools/certified_shifted_logs.py >
    crates/numkit/tests/certified_shifted_logs.txt.
"""

import decimal as d

from transcendental import vector


def cases(p, emin, emax, inputs, ops=("log2p1", "log10p1")):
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
            x = (d.Decimal(base).ln() * d.Decimal(y)).exp() - 1
        with d.localcontext(prec=82):
            yield (+x).next_minus()
            yield (+x).next_plus()


if __name__ == "__main__":
    cases(1, 0, 0, ["-0.85", "-0.2", "0.125", "0.95", "1.123e20"])
    for base in (2, 10):
        targets = ("0.125", "-0.1245", "0.00995", "-0.00005", "0.00005")
        cases(3, -2, 3, nearby(base, targets), [f"log{base}p1"])
        cases(2, -95, 96, nearby(base, ("1.25e-70", "-1.25e-70")), [f"log{base}p1"])
    with d.localcontext(prec=88):
        for x in map(d.Decimal, ("3", "99", "-0.75", "-0.999")):
            cases(8, -95, 96, [x.next_minus(), x.next_plus()])
    cases(7, -95, 96, [
        "1e-27", "1e-25", "-1e-23", "1e-99", "-1e-100",
        "1.1e-101", "-0." + "9" * 95 + "8", "1e104",
    ])
    cases(16, -383, 384, [
        "-1e-397", "1e-398", "0.019", "-0.723", "76.321",
        "9" * 74 + "8", "9" * 74 + ".01",
    ])
    cases(70, -6143, 6144, ["-0.34567", "0.12345", "1.004e51", "-1.1e-3350"])
    cases(19, -999999999, 999999999, ["1e-100000", "-3.9e-100000", "3.4e100000"])
