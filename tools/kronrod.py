"""Generate the Gauss 7 / Kronrod 15 decimal table with mpmath 1.3.0."""

from pathlib import Path

from mpmath import mp


def moment(k):
    return mp.mpf(0) if k % 2 else mp.mpf(2) / (k + 1)


def legendre_moment(k):
    # Integral of 16 P_7(x) x^k from -1 to 1.
    return sum(c * moment(k + j) for j, c in [(7, 429), (5, -693), (3, 315), (1, -35)])


def generate():
    mp.dps = 140
    # Find the even monic extension E_8 so P_7 E_8 integrates to zero
    # against every monomial of degree <= 8. Even powers vanish by parity.
    odd = [1, 3, 5, 7]
    a = [[legendre_moment(i + j) for j in range(0, 8, 2)] for i in odd]
    c = mp.lu_solve(a, [-legendre_moment(i + 8) for i in odd])
    extension = mp.polyroots([1, 0, c[3], 0, c[2], 0, c[1], 0, c[0]])
    gauss, weights = mp.gauss_quadrature(7, "legendre")
    g = [(mp.mpf(0), weights[3])] + [(gauss[i], weights[i]) for i in range(4, 7)]
    positive = sorted(g + [(x, mp.mpf(0)) for x in extension if x > 0])
    nodes = [(-x, w) for x, w in reversed(positive[1:])] + positive
    matrix = [[x**k for x, _ in nodes] for k in range(15)]
    kronrod = mp.lu_solve(matrix, [moment(k) for k in range(15)])
    rows = [tuple(mp.nstr(v, 90) for v in (x, w, wk)) for (x, w), wk in zip(nodes, kronrod)]
    # Check the rounded table that Rust will read.
    data = [tuple(map(mp.mpf, row)) for row in rows]
    if len(data) != 15 or any(not (-1 < x < 1 and w >= 0 and wk > 0) for x, w, wk in data):
        raise ArithmeticError("bad node or weight")
    for column, degree in [(1, 13), (2, 23)]:
        for k in range(degree + 1):
            value = mp.fsum(row[column] * row[0]**k for row in data)
            if abs(value - moment(k)) > mp.mpf("1e-87"):
                raise ArithmeticError((column, k))
    return "".join(" ".join(row) + "\n" for row in rows)


if __name__ == "__main__":
    Path("crates/numkit/src/kronrod.txt").write_text(generate(), encoding="ascii")
