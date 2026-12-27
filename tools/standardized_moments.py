"""Reference skewness and excess kurtosis in millionths from centered fractions."""
from fractions import Fraction
from math import ceil, floor, isqrt
from pathlib import Path

from higher_moments import samples

SCALE = 10**6


def root(x, negative):
    x *= SCALE**2
    lo = isqrt(floor(x))
    hi = lo + (x != lo**2)
    midpoint = (2*lo + 1)**2
    nearest = hi if 4*x > midpoint or (4*x == midpoint and lo % 2) else lo
    return (-nearest, -hi, -lo) if negative else (nearest, lo, hi)


def cases():
    for row in samples():
        n = len(row)
        if n < 4 or min(row) == max(row):
            continue
        mean = Fraction(sum(row), n)
        m2, m3, m4 = (sum((a - mean)**k for a in row) / n for k in (2, 3, 4))
        squared = m3**2 / m2**3
        excess = m4 / m2**2 - 3
        for sample in (0, 1):
            if sample:
                squared *= Fraction(n * (n-1), (n-2)**2)
                excess = ((n+1)*excess + 6) * Fraction(n-1, (n-2)*(n-3))
            y = SCALE * excess
            yield sample, *root(squared, m3 < 0), round(y), floor(y), ceil(y), *row


if __name__ == "__main__":
    Path("crates/numkit/tests/standardized_moments.txt").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in cases())
    )
