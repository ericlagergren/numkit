"""Outward real power and logarithm references for independent inputs."""
from fractions import Fraction

import flint
from flint import arb, ctx

from reference import BITS, PLACES, SCALE, decimal, dyadic


def exact(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


def endpoints(value):
    lo, hi = dyadic(value.lower()), dyadic(value.upper())
    left = (lo.numerator * SCALE) // lo.denominator
    right = -((-hi.numerator * SCALE) // hi.denominator)
    a, b = decimal(left), decimal(right)
    if not (Fraction(a) <= lo <= hi <= Fraction(b) and right - left <= 1):
        raise ValueError(value)
    return a, b


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# operation x exponent-or-base lower upper")
    for arg in ["0.125", "0.5", "1.25", "2", "3.5"]:
        x = exact(arg)
        print("exp", arg, 0, *endpoints(x.exp()))
        print("ln", arg, 0, *endpoints(x.log()))
        for y in ["-1.25", "0.375", "0.75"]:
            print("pow", arg, y, *endpoints(x ** exact(y)))
        for b in ["0.75", "1.5", "2.25"]:
            print("log", arg, b, *endpoints(x.log() / exact(b).log()))
