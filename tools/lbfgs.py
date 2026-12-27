"""Exact rational, full-matrix inverse BFGS reference with two retained pairs."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def inverse(pairs):
    # Reconstruct the matrix from scratch at every iterate.
    i = range(3)
    scale = Q(1)
    if pairs:
        s, y = pairs[-1]
        scale = dot(s, y) / dot(y, y)
    h = [[scale * (j == k) for k in i] for j in i]
    for s, y in pairs:
        rho = 1 / dot(s, y)
        v = [[(j == k) - rho * s[j] * y[k] for k in i] for j in i]
        h = mul(mul(v, h), list(zip(*v)))
        h = [[h[j][k] + rho * s[j] * s[k] for k in i] for j in i]
    return h


def sample(x):
    a = [[4, 1, 0], [1, 5, 1], [0, 1, 6]]
    b = [1, -1, 2]
    ax = [dot(row, x) for row in a]
    g = [v - w for v, w in zip(ax, b)]
    return dot(ax, x) / 2 - dot(b, x), g


def text(x):
    with localcontext() as c:
        c.prec = 48
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def trajectory():
    x = list(map(Q, [2, -3, 1]))
    f, g = sample(x)
    pairs = []
    for _ in range(6):
        d = [-dot(row, g) for row in inverse(pairs)]
        slope = dot(g, d)
        assert slope < 0
        alpha = Q(1) / max(Q(1), *map(abs, g)) if not pairs else Q(1)
        # Each reference step is accepted without backtracking.
        s = [alpha * v for v in d]
        x = [a + b for a, b in zip(x, s)]
        value, gradient = sample(x)
        assert value <= f + alpha * slope / 10000
        assert abs(dot(gradient, d)) <= -9 * slope / 10
        y = [a - b for a, b in zip(gradient, g)]
        pairs = (pairs + [(s, y)])[-2:]
        f, g = value, gradient
        yield " ".join(map(text, [*x, f, *g]))


if __name__ == "__main__":
    path = Path("crates/numkit/tests/lbfgs.txt")
    path.write_text("\n".join(trajectory()) + "\n")
