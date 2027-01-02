"""Generate Gaussian witnesses above historical destination and seed limits.

Run python3 -B tools/certified_gaussian_precision.py >
    crates/numkit/tests/certified_gaussian_precision.txt.
"""

import decimal as d

from certified_gaussian_inverse import forward, inverse
from certified_normal import bound
from transcendental import DOWN, UP, finish


def witness(op, x, precision, enclosure):
    ctx = d.Context(prec=precision, Emin=-6143, Emax=6144, traps=[], clamp=1)
    lo, hi = enclosure
    a, b = (finish(ctx, d.ROUND_HALF_EVEN, value) for value in (lo, hi))
    if lo > hi or a != b or lo <= d.Decimal(a.split(":")[0]) <= hi:
        raise ArithmeticError((op, x, lo, hi, a, b))
    print(ctx.Emin, ctx.Emax, precision, op, x, a)


if __name__ == "__main__":
    for op in ("erf", "erfc", "cdf", "sf", "pdf"):
        x = d.Decimal("0" if op == "pdf" else "0.5")
        if op in ("erf", "erfc"):
            enclosure = tuple(forward(op + "_inv", x, side, 4140) for side in (DOWN, UP))
        else:
            enclosure = tuple(bound(op, x, side, bits=16624, places=4180)
                              for side in (DOWN, UP))
        witness(op, x, 4097, enclosure)

    for op, value in (("erf_inv", "-0.5"), ("erfc_inv", "0.001"), ("normal_inv", "0.25")):
        x = d.Decimal(value)
        witness(op, x, 513, inverse(op, x, 565))

    # A three-digit destination whose inexact result still needs a seed
    # wider than 512 digits. The rounded inverse is 0.125 on both sides.
    op = "erfc_inv"
    center = d.Decimal("0.125")
    ctx = d.Context(prec=560)
    below = ctx.next_minus(forward(op, center, DOWN, 620))
    above = ctx.next_plus(forward(op, center, UP, 620))
    for x in (below, above):
        witness(op, x, 3, inverse(op, x, 620))
