"""Enclose both components of principal square roots using Acb."""

from fractions import Fraction

import flint
from flint import acb, ctx

PLACES = 105


def endpoints(x):
    if x.is_exact():
        v = x.unique_fmpz()
        if v is None:
            raise ArithmeticError(x)
        return str(v), str(v)
    scaled = x * 10**PLACES
    lo = scaled.floor().unique_fmpz()
    if lo is None or not lo < scaled < lo + 1:
        raise ArithmeticError(x)
    return f"{lo}e-{PLACES}", f"{lo + 1}e-{PLACES}"


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 768
    xs = [-4, -3, -1, 0, 1, 3, 4]
    ys = ["-4", "-2", "-1", "-0.25", "0", "0.25", "1", "2", "4"]
    grid = [(x, y) for x in xs for y in ys]
    grid.extend((x, y) for x in [-4, 4] for y in ["-1e-30", "1e-30"])
    for x, y in grid:
        f = Fraction(y)
        z = acb(x) + acb(0, f.numerator) / f.denominator
        root = z.sqrt()
        print(x, y, *endpoints(root.real), *endpoints(root.imag))
