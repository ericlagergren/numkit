"""Acb references for Cartesian components of exp, log and sqrt."""

from fractions import Fraction

import flint
from flint import acb, arb, ctx

PLACES = 104


def value(text):
    x = Fraction(text)
    return arb(x.numerator) / x.denominator


def endpoints(x, places=PLACES):
    scaled = x * 10**places
    lo = scaled.floor().unique_fmpz()
    if lo is None:
        raise ArithmeticError(x)
    if scaled == lo:
        return (str(x.unique_fmpz()),) * 2 if x.is_integer() else (f"{lo}e-{places}",) * 2
    if not lo < scaled < lo + 1:
        raise ArithmeticError(x)
    return f"{lo}e-{places}", f"{lo + 1}e-{places}"


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 768
    grid = [(x, y) for x in [-2, 0, 2] for y in [-3, -1, 0, 1, 3] if x or y]
    grid.extend([
        ("-2.1", "0.000001"),
        ("-2.1", "-0.000001"),
        ("0.7", "0.713"),
        ("-0.6", "-0.8125"),
        ("0.125", "1.57079"),
        ("7", "0.78"),
        ("-12", "-6.2"),
        ("5", "12345.67"),
    ])
    for x, y in grid:
        z = acb(value(x), value(y))
        parts = [v for w in (z.exp(), z.log(), z.sqrt()) for v in (w.real, w.imag)]
        print(x, y, *(s for v in parts for s in endpoints(v)))
