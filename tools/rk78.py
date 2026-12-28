"""Check all rooted trees through order eight and emit RKF78 stage traces."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from math import prod


# Fehlberg, NASA TR R-287 (1968). Use the individual rational entries
# independently of the common-denominator rows of the Rust solver.
A = [
    [],
    [F(2, 27)],
    [F(1, 36), F(1, 12)],
    [F(1, 24), 0, F(1, 8)],
    [F(5, 12), 0, F(-25, 16), F(25, 16)],
    [F(1, 20), 0, 0, F(1, 4), F(1, 5)],
    [F(-25, 108), 0, 0, F(125, 108), F(-65, 27), F(125, 54)],
    [F(31, 300), 0, 0, 0, F(61, 225), F(-2, 9), F(13, 900)],
    [2, 0, 0, F(-53, 6), F(704, 45), F(-107, 9), F(67, 90), 3],
    [F(-91, 108), 0, 0, F(23, 108), F(-976, 135), F(311, 54),
     F(-19, 60), F(17, 6), F(-1, 12)],
    [F(2383, 4100), 0, 0, F(-341, 164), F(4496, 1025), F(-301, 82),
     F(2133, 4100), F(45, 82), F(45, 164), F(18, 41)],
    [F(3, 205), 0, 0, 0, 0, F(-6, 41), F(-3, 205), F(-3, 41),
     F(3, 41), F(6, 41), 0],
    [F(-1777, 4100), 0, 0, F(-341, 164), F(4496, 1025), F(-289, 82),
     F(2193, 4100), F(51, 82), F(33, 164), F(12, 41), 0, 1],
]
B = [F(34, 105), F(9, 35), F(9, 35), F(9, 280), F(9, 280)]
HIGH = [0] * 5 + B + [0, F(41, 840), F(41, 840)]
LOW = [F(41, 840)] + [0] * 4 + B + [F(41, 840), 0, 0]


@cache
def order(tree):
    return 1 + sum(map(order, tree))


@cache
def density(tree):
    return order(tree) * prod(map(density, tree))


def children(nodes, trees, start=0):
    """Unordered multisets of children containing exactly nodes vertices."""
    if nodes == 0:
        yield ()
        return
    for i in range(start, len(trees)):
        tree = trees[i]
        if order(tree) > nodes:
            break
        for tail in children(nodes - order(tree), trees, i):
            yield (tree,) + tail


def dot(row, values):
    return sum(a * b for a, b in zip(row, values, strict=True))


@cache
def stage(tree, i):
    return prod(dot(A[i], [stage(child, j) for j in range(i)]) for child in tree)


def verify():
    trees = []
    for n, count in enumerate([1, 1, 2, 4, 9, 20, 48, 115], 1):
        level = list(children(n - 1, trees))
        assert len(set(level)) == len(level) == count
        trees.extend(level)
        failures = 0
        for tree in level:
            weights = [stage(tree, i) for i in range(13)]
            target = F(1, density(tree))
            assert dot(HIGH, weights) == target
            failures += dot(LOW, weights) != target
        assert failures == (40 if n == 8 else 0)


def decimal(x):
    with localcontext() as ctx:
        ctx.prec = 36
        return Decimal(x.numerator) / Decimal(x.denominator)


def generate():
    verify()
    for name, f in [("linear", lambda t, y: y), ("forced", lambda t, y: t + y*y)]:
        for h in [F(1, 4), F(-1, 4)]:
            slopes = []
            for i, row in enumerate(A, 1):
                t = h * sum(row)
                y = 1 + h * dot(row, slopes)
                print(name, decimal(h), i, decimal(t), decimal(y))
                slopes.append(f(t, y))
            high = 1 + h * dot(HIGH, slopes)
            low = 1 + h * dot(LOW, slopes)
            print(name, decimal(h), "result", decimal(high), decimal(abs(high - low)))


if __name__ == "__main__":
    generate()
