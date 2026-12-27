"""Generate least-squares coefficient references with exact centered fractions."""
from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from random import Random


def samples():
    yield [(0, 1), (3, 2)]
    yield [(0, 2), (8, 3)]
    yield [(0, 2), (8, 1)]
    yield [(5, 6), (-3, 6), (-3, 6)]
    yield [(1000001, 1), (1000002, 5), (1000004, -2)]
    rng = Random(72)
    for n in range(2, 10):
        for _ in range(3):
            yield [(rng.randint(-30, 30), rng.randint(-30, 30)) for _ in range(n)]


def rounded(x):
    return round(x * 100), floor(x * 100), ceil(x * 100)


def cases():
    for pairs in samples():
        xbar, ybar = (Fraction(sum(column), len(pairs)) for column in zip(*pairs))
        numerator = sum((x - xbar) * (y - ybar) for x, y in pairs)
        denominator = sum((x - xbar) ** 2 for x, _ in pairs)
        slope = numerator / denominator
        intercept = ybar - xbar * slope
        yield *rounded(slope), *rounded(intercept), *(a for pair in pairs for a in pair)


if __name__ == "__main__":
    Path("crates/numkit/tests/regression.txt").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in cases())
    )
