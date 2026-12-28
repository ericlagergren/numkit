"""Regenerate decimal asin and acos witnesses with directed MPFR and libmpdec.

Run python3 -B tools/certified_arcs.py > crates/numkit/tests/certified_arcs.txt.
"""

import decimal as d

from certified_atan import near_boundaries
from transcendental import vector


def cases(op, p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        for signed in (x, x.copy_negate()):
            print(emin, emax, end=" ")
            vector(ctx, op, signed)


if __name__ == "__main__":
    for op in ("asin", "acos"):
        cases(op, 1, 0, 0, ["0.001", "0.1", "0.5", "0.9"])
        cases(op, 3, -2, 3, ["0.00005", "0.01", *near_boundaries(op)])
        with d.localcontext(prec=100):
            tie = d.Decimal("1.234565e-20")
            cases(op, 6, -20, 20, [
                tie, tie - d.Decimal("1e-55"), tie - d.Decimal("1e-90"),
                "1e-20", "1e-25", "1.5e-25", "3e-60",
            ])
        cases(op, 16, -383, 384, [
            "0.7999999999999999999", "0.8", "0.8000000000000000001",
            *("0." + "9" * k for k in [18, 120, 500, 1000]),
        ])
        cases(op, 80, -6143, 6144, ["0.125", "0.5", "0.99", "0." + "9" * 180])
