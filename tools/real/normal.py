"""Independent outward Arb references for both standard normal tails."""

from fractions import Fraction

import flint
from flint import arb, ctx

from reference import dyadic

BITS = 3840
DIGITS = 140


def endpoints(value):
    lo, hi = dyadic(value.lower()), dyadic(value.upper())
    if not 0 < lo <= hi < 1:
        raise ValueError(value)
    # Keep relative accuracy even for the probability below 10^-891.
    places = DIGITS + len(str(lo.denominator)) - len(str(lo.numerator))
    scale = 10**places
    left = (lo.numerator * scale) // lo.denominator
    right = -((-hi.numerator * scale) // hi.denominator)
    a, b = f"{left}e-{places}", f"{right}e-{places}"
    if not (0 < Fraction(a) <= lo <= hi <= Fraction(b) <= 1 and right - left <= 1):
        raise ValueError(value)
    return a, b


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} digits={DIGITS}")
    print("# x cdf.lower cdf.upper sf.lower sf.upper")
    inputs = ["1e-20", "0.125", "1", "2.5", "8", "9.9999", "10", "10.0001",
              "11", "16", "40", "64"]
    for t in [f"-{s}" for s in reversed(inputs)] + ["0"] + inputs:
        f = Fraction(t)
        z = arb(f.numerator) / f.denominator / arb(2).sqrt()
        print(t, *endpoints((-z).erfc() / 2), *endpoints(z.erfc() / 2))
