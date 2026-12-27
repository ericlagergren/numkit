"""Exact centered moments in hundredths from independently computed deviations."""
from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from random import Random


def samples():
    yield [0]
    yield [100, 100, 100]
    yield [0, 100]
    yield [0, 0, 300]
    yield [0, 0, -300]
    yield [10**17, 10**17 + 23, 10**17 - 72]
    rng = Random(1138)
    for n in range(2, 11):
        for _ in range(3):
            yield [rng.randint(-3000, 3000) for _ in range(n)]


def cases():
    for row in samples():
        x = [Fraction(c, 100) for c in row]
        mean = sum(x) / len(x)
        results = []
        for k in (3, 4):
            y = 100 * sum((a - mean)**k for a in x) / len(x)
            results.extend((round(y), floor(y), ceil(y)))
        yield *results, *row


if __name__ == "__main__":
    Path("crates/numkit/tests/higher_moments.txt").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in cases())
    )
