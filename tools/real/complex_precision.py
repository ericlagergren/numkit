"""Generate decimal endpoint witnesses above the old complex precision limit."""
from fractions import Fraction

import flint
from flint import acb, ctx

from reference import dyadic

PLACES = 4130
SCALE = 10**PLACES


def endpoints(value):
    lo, hi = dyadic(value.lower()), dyadic(value.upper())
    left = (lo.numerator * SCALE) // lo.denominator
    right = -((-hi.numerator * SCALE) // hi.denominator)
    if not (Fraction(left, SCALE) <= lo <= hi <= Fraction(right, SCALE)
            and right - left <= 1):
        raise ArithmeticError("complex oracle endpoints were not separated at the requested scale")
    return f"{left}e-{PLACES}", f"{right}e-{PLACES}"


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 14_000
    z = acb(0.5, 0.25)  # Both coordinates are exact dyadics.
    w = acb(0.25, -0.125)
    for name, value in (("exp", z.exp()), ("ln", z.log()), ("atan", z.atan()),
                        ("asin", z.asin()), ("pow", z**w)):
        print(name, *endpoints(value.real), *endpoints(value.imag))
