"""Exact dense BFGS models and direct free-coordinate solves for a box."""
from fractions import Fraction as Q
from pathlib import Path

from lbfgs import dot, text


H = [[4, 1, 0, 0], [1, 5, 1, 0], [0, 1, 6, 1], [0, 0, 1, 5]]
C = [-4, -4, 8, 5]
LOWER = [-1, 0, -1, 1]
UPPER = [1, 1, 0, 1]
I = range(4)


def product(b, v):
    return [dot(row, v) for row in b]


def sample(x):
    hx = product(H, x)
    return dot(hx, x) / 2 + dot(C, x), [hx[i] + C[i] for i in I]


def hessian(history):
    scale = Q(1)
    if history:
        s, y = history[-1]
        scale = dot(y, y) / dot(s, y)
    b = [[scale * (i == j) for j in I] for i in I]
    for s, y in history:
        bs = product(b, s)
        for i in I:
            for j in I:
                b[i][j] += y[i] * y[j] / dot(y, s) - bs[i] * bs[j] / dot(bs, s)
    return b


def face_step(x, g, b):
    def project(i, value):
        return min(Q(UPPER[i]), max(Q(LOWER[i]), value))

    # Restrict the quadratic to each piece of the projected ray.
    t = [max(Q(0), (x[i] - (LOWER[i] if g[i] > 0 else UPPER[i])) / g[i])
         if g[i] else Q(0) for i in I]
    for start in sorted({Q(0), *t}):
        z = [project(i, x[i] - start * g[i]) for i in I]
        d = [-g[i] if t[i] > start else Q(0) for i in I]
        descent = -dot(g, d) - dot([z[i] - x[i] for i in I], product(b, d))
        if descent <= 0:
            break
        stop = start + descent / dot(product(b, d), d)
        if stop < min(k for k in t if k > start):
            z = [project(i, x[i] - stop * g[i]) for i in I]
            break

    # Solve the complete free block by Gauss-Jordan elimination.
    free = [i for i in I if LOWER[i] < z[i] < UPPER[i]]
    change = product(b, [z[i] - x[i] for i in I])
    block = [[b[i][j] for j in free] + [-g[i] - change[i]] for i in free]
    for k, row in enumerate(block):
        row[:] = [a / row[k] for a in row]
        for j, other in enumerate(block):
            if j != k:
                other[:] = [a - other[k] * r for a, r in zip(other, row)]
    correction = [Q(0)] * 4
    step = Q(1)
    for i, row in zip(free, block):
        v = correction[i] = row[-1]
        if v:
            bound = LOWER[i] if v < 0 else UPPER[i]
            step = min(step, (bound - z[i]) / v)
    return [z[i] - x[i] + step * correction[i] for i in I]


def trajectory():
    x = list(map(Q, [-1, 0, 0, 1]))
    f, g = sample(x)
    history = []
    calls = 1
    for _ in range(6):
        step = face_step(x, g, hessian(history))
        assert dot(step, g) < 0
        while True:
            point = [x[i] + step[i] for i in I]
            value, gradient = sample(point)
            calls += 1
            if value - f <= dot(step, g) / 10000:
                break
            step = [v / 2 for v in step]
        y = [gradient[i] - g[i] for i in I]
        assert dot(step, y) > 0
        history = (history + [(step, y)])[-2:]
        x, f, g = point, value, gradient
        yield " ".join([str(calls), *map(text, [*x, f, *g])])


if __name__ == "__main__":
    Path("crates/numkit/tests/lbfgs_bounded.txt").write_text(
        "\n".join(trajectory()) + "\n"
    )
