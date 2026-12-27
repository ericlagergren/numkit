"""Generate exact centered two-pass moment references using Python Fraction."""

from fractions import Fraction as F


def reference(rows):
    n = len(rows)
    x, y = zip(*rows)
    a, b = sum(x) / n, sum(y) / n
    xx = sum((u - a) ** 2 for u in x)
    yy = sum((v - b) ** 2 for v in y)
    xy = sum((u - a) * (v - b) for u, v in rows)
    slope = xy / xx
    yield a
    yield b
    for divisor in [n, n - 1]:
        yield xx / divisor
        yield yy / divisor
        yield xy / divisor
    yield slope
    yield b - slope * a
    yield xy * abs(xy) / (xx * yy)


def cases():
    yield [(1, 2), (2, 4)]
    yield [(1, 0), (2, 1), (3, 0)]
    yield [("1/2", "3/7"), ("5/9", "-2/11"), (0, "1/5"), ("1/2", "1/3")]
    yield [(0, 0), (0, 1), (-4, 9), (2, 3), (1, 0), (-1, 8)]
    yield [(F(1, k), F(k - 8, k + 2)) for k in [3, 7, 11, 13, 17, 19, 23]]
    yield [(F(2**300 + i, 37), F(3**180 - i * i, 101)) for i in [0, 1, 3, 7]]


if __name__ == "__main__":
    for case in cases():
        data = [(F(x), F(y)) for x, y in case]
        print(*reference(data), *(v for row in data for v in row))
