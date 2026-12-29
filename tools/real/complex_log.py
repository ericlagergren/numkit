"""Independent Acb enclosures of the principal natural logarithm."""

import flint
from flint import acb, arb, ctx

from argument import value
from erf import endpoints
from reference import BITS, PLACES


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x y re.lower re.upper im.lower im.upper")
    grid = [-4, -2, -1, 0, 1, 2, 4]
    points = [(x, y) for x in grid for y in grid if x or y]
    for t in ["-1e-30", "1e-30"]:
        points.extend([(-1, t), (1, t), (t, -1), (t, 1)])
    points.extend([("0.6", "0.75"), ("0.625", "0.8125"), ("-0.25", "-0.125")])
    for x, y in points:
        z = acb(value(x), value(y)).log()
        print(x, y, *endpoints(z.real), *endpoints(z.imag))
    for e in [900000000000000000, -900000000000000000]:
        z = arb(10).log() * e + acb(1, 1).log()
        print(f"1e{e}", f"1e{e}", *endpoints(z.real), *endpoints(z.imag))
