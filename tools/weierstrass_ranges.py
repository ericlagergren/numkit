"""Sample measured ℘ by Acb lattice reconstruction in python-flint 0.9."""

from fractions import Fraction

from flint import acb, ctx

from weierstrass_p import reference


def boxes():
    yield "0.25", "1", "-4", "4", "-4", "4"
    yield "-1", "-0.375", "-4", "0", "0", "4"
    yield "0.25", "0.75", "3", "3", "-1", "1"
    yield "1", "1", "-4", "4", "1", "4"
    yield "0.125", "0.5", "4", "64", "-256", "-1"
    yield "2", "4", "-0.015625", "0.015625", "-0.0009765625", "0.0009765625"
    yield "-1", "0.5", "-3", "3", "-1", "1"
    yield "-0.5", "0", "-4", "4", "-4", "4"


def axis(a, b):
    lo, hi = Fraction(a), Fraction(b)
    return sorted({lo, (lo + hi) / 2, hi})


def evaluate(x, a, b):
    def exact(v):
        return acb(v.numerator) / v.denominator

    t = exact(x)
    if a == b == 0:
        return (1 / t**2).real
    v = reference(t, exact(a), exact(b))
    assert v.imag.contains(0)
    return v.real


def samples(l, h, a, b, c, d):
    xs = [x for x in axis(l, h) if x]
    ys, zs = axis(a, b), axis(c, d)
    points = [evaluate(x, y, z) for x in xs for y in ys for z in zs]
    scale = 10**145
    lo = min(int((v * scale).lower().floor().unique_fmpz()) for v in points)
    hi = max(int((v * scale).upper().ceil().unique_fmpz()) for v in points)
    if Fraction(l) <= 0 <= Fraction(h):
        return f"{lo}e-145", "Infinity"
    return f"{lo}e-145", f"{hi}e-145"


if __name__ == "__main__":
    ctx.dps = 375
    for args in boxes():
        print(*args, *samples(*args))
