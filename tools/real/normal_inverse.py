"""Independent inverse standard normal references via Arb erfcinv."""

from fractions import Fraction

import flint
from flint import arb, ctx

from reference import dyadic

BITS = 4096
PLACES = 140


def endpoints(value):
    lo, hi = dyadic(value.lower()), dyadic(value.upper())
    scale = 10**PLACES
    left = (lo.numerator * scale) // lo.denominator
    right = -((-hi.numerator * scale) // hi.denominator)
    a, b = f"{left}e-{PLACES}", f"{right}e-{PLACES}"
    if not (-64 <= Fraction(a) <= lo <= hi <= Fraction(b) <= 64 and right - left <= 1):
        raise ArithmeticError(value)
    return a, b


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# probability isf.lower isf.upper")
    for p in [
        "1e-891", "1e-350", "1e-100", "1e-24", "1e-23",
        "0.000001", "0.025", "0.125", "0.49999999999999999999",
        "0.5", "0.875", "0.975", "0." + "9" * 40,
    ]:
        q = Fraction(p)
        z = (arb(2 * q.numerator) / q.denominator).erfcinv() * arb(2).sqrt()
        print(p, *endpoints(z))
