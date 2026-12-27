"""Fraction vectors for multiplication and division to a specific quantum."""
from fractions import Fraction
import random


def rounded(value, mode, low, high):
    if value is None:
        return "zero_divisor"
    q, r = divmod(abs(value.numerator), value.denominator)
    d = value.denominator
    increment = {
        "half_ceiling": 2*r > d or (2*r == d and value > 0),
        "half_floor": 2*r > d or (2*r == d and value < 0),
        "half_even": 2*r > d or (2*r == d and q % 2 == 1),
        "half_up": 2*r >= d,
        "half_down": 2*r > d,
        "down": False,
        "up": True,
        "floor": value < 0,
        "ceiling": value > 0,
        "05up": q % 5 == 0,
    }[mode]
    q += int(bool(r) and increment)
    n = -q if value < 0 else q
    return str(n) if low <= n <= high else "overflow"


def cases(kind, width, scale):
    # Runtime types use different input scales and an explicit destination.
    sa, sb = (-2, 3) if kind == "scaled" else (scale, scale)
    if kind == "numeric":
        high = 10**width - 1
        low = -high
    else:
        low = -(2**(width - 1))
        high = -low - 1
    pairs = [(low, -1), (high, 1), (low, high), (low, low), (0, 0), (1, 0),
             (0, -1), (high, high), (1, 2), (-3, 2), (5, -2), (-5, 2)]
    rng = random.Random(f"numkit-1091-{kind}-{width}-{scale}")
    while len(pairs) < 128:
        pairs.append((rng.randint(low, high), rng.randint(low, high)))
    for i, (x, y) in enumerate(pairs):
        a = x * Fraction(10)**-sa
        b = y * Fraction(10)**-sb
        factor = Fraction(10)**scale
        for mode in ["half_even", "half_up", "half_down", "half_ceiling", "half_floor", "ceiling", "floor", "down", "up", "05up"]:
            product = "-" if kind == "scaled" else rounded(a*b*factor, mode, low, high)
            quotient = rounded(a/b*factor if b else None, mode, low, high)
            print(f"{kind}{width}", i, mode, scale, f"{x}e{-sa}", f"{y}e{-sb}", product, quotient)


for bits in [32, 64, 96, 128, 256]:
    cases("fixed", bits, -2)
for precision, scale in [(1, 0), (18, 2), (38, -3), (76, 40)]:
    cases("numeric", precision, scale)
for bits in [56, 96, 128, 256]:
    cases("scaled", bits, -2)
