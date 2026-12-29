"""Principal arguments at exact rational input points for box tests."""
from fractions import Fraction

import flint
from flint import acb, arb, ctx

from erf import endpoints
from reference import BITS, PLACES


def value(text):
    q = Fraction(text)
    return arb(q.numerator) / q.denominator


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x y arg_lower arg_upper")
    grid = [-4, -2, -1, 0, 1, 2, 4]
    points = [(x, y) for x in grid for y in grid if x or y]
    for t in ["-1e-30", "1e-30"]:
        points.extend([(-4, t), (4, t), (t, -2), (t, 2)])
    for x, y in points:
        angle = acb(value(x), value(y)).arg()
        print(x, y, *endpoints(angle))
