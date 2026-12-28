"""Outward decimal endpoint fixtures for the two Gaussian error functions."""
from fractions import Fraction

import flint
from flint import arb, ctx

from reference import BITS, PLACES, SCALE, decimal, dyadic


def endpoints(value):
    lo = dyadic(value.lower())
    hi = dyadic(value.upper())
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
    print("# x erf.lower erf.upper erfc.lower erfc.upper")
    inputs = ["1e-20", "0.125", "1", "2.5", "4", "7.9999", "8"]
    for t in [f"-{s}" for s in reversed(inputs)] + ["0"] + inputs:
        f = Fraction(t)
        x = arb(f.numerator) / f.denominator
        print(t, *endpoints(x.erf()), *endpoints(x.erfc()))
