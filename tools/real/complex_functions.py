"""Outward decimal endpoints from independent Acb point evaluations."""

from fractions import Fraction
from itertools import product

import flint
from flint import acb, arb, ctx

from reference import BITS, PLACES, SCALE, decimal, dyadic


def real(text):
    value = Fraction(text)
    return arb(value.numerator) / value.denominator


def endpoints(value):
    lo, hi = dyadic(value.lower()), dyadic(value.upper())
    left = (lo.numerator * SCALE) // lo.denominator
    right = -((-hi.numerator * SCALE) // hi.denominator)
    a, b = decimal(left), decimal(right)
    if not (Fraction(a) <= lo <= hi <= Fraction(b) and right - left <= 1):
        raise ValueError(value)
    return a, b


def points():
    yield from product(("-2", "-1", "0", "1", "2"), repeat=2)
    yield "1e-20", "-1e-18"
    yield "1.57079632679489661923132", "-0.7"
    yield "-3.14159265358979323846264", "1.57079632679489661923132"
    yield "18", "-15"
    yield "-20", "12.5"


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x y followed by real and imaginary lower/upper pairs for exp sin cos")
    for x, y in points():
        z = acb(real(x), real(y))
        values = [z.exp(), z.sin(), z.cos()]
        print(x, y, *(e for v in values for c in (v.real, v.imag) for e in endpoints(c)))


if __name__ == "__main__":
    main()
