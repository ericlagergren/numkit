"""Arb antiderivative differences for signed subinterval integrals."""

import flint
from flint import arb, ctx

from erf import endpoints
from reference import BITS, PLACES


def primitives(x):
    y = 1 + x
    return x.exp(), -x.cos(), x.sin(), y.log(), y * (y.log() - 1)


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# a=i/8, b=j/8. Integrands exp(x), sin(x), cos(x), 1/(1+x), ln(1+x)")
    for i, j in [(-4, 4), (-3, -1), (-1, -3), (-2, 3), (4, -3), (1, 4), (4, 1)]:
        left = primitives(arb(i) / 8)
        right = primitives(arb(j) / 8)
        values = [b - a for a, b in zip(left, right, strict=True)]
        if i == -j:
            values[1] = arb(0)  # The sine is odd.
        row = [s for value in values for s in endpoints(value)]
        print(i, j, *row)
    print("pi/4", *endpoints(arb.pi() / 4))
