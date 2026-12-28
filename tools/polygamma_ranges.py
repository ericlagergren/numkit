"""Outward polygamma windows via Hurwitz zeta in python-flint 0.9."""

from fractions import Fraction
from math import factorial

from flint import arb, ctx


def text(x):
    # Inputs are multiples of 1/8. Keep the conversion exact.
    return f"{int(1000 * x)}e-3"


def windows():
    for n in range(1, 33):
        a = Fraction(n + 2, 8)
        b = Fraction(28 * n + 41, 8)
        scale = factorial(n) * (-1) ** (n + 1)
        values = []
        for j in range(9):
            x = ((8 - j) * a + j * b) / 8
            t = arb(x.numerator) / x.denominator
            values.append(arb(n + 1).zeta(t) * scale)
        if n % 2:
            values.reverse()
        assert all(x < y for x, y in zip(values, values[1:]))
        lo = (values[0] * 10**180).lower().floor().unique_fmpz()
        hi = (values[-1] * 10**180).upper().ceil().unique_fmpz()
        yield n, text(a), text(b), f"{int(lo)}e-180", f"{int(hi)}e-180"


if __name__ == "__main__":
    ctx.dps = 280
    for row in windows():
        print(*row)
