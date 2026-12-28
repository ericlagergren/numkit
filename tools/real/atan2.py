"""Principal polar angles at rational inputs. See ../../docs/real/EVIDENCE.md."""
from fractions import Fraction

import flint
from flint import arb, ctx

from reference import BITS, PLACES, SCALE, decimal, dyadic


def exact(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


def endpoints(y, x):
    value = arb.atan2(exact(y), exact(x))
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
    print("# y x atan2.lower atan2.upper")
    for y in range(-2, 3):
        for x in range(-2, 3):
            if y or x:
                print(y, x, *endpoints(y, x))
    for y, x in [
        ("0.1234", "-0.7654321"), ("-0.7654321", "0.1234"),
        ("1e-40", "-1"), ("-1e-40", "-1"),
        ("1e40", "1e-40"), ("-1e40", "-1e-40"),
    ]:
        print(y, x, *endpoints(y, x))
