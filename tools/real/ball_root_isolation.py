"""Exact real root brackets for families with independent ball coefficients."""

from itertools import product

import sympy as sp


# Domain and descending (center, radius) pairs. The interval endpoints
# and centers of every uncertain coefficient are tested independently.
CASES = [
    (-2, 2, [(1, 0), (0, 0), (-2, 1)]),
    (-3, 3, [(1, 0), (0, 1), (-2, 1)]),
    (-1, 1, [(0, 1), (0, 0), (8, 0), (-1, 1)]),
    (-2, 2, [(1, 0), (0, 0), (-1, 0), (0, 0)]),
    (-2, 3, [(1, 0), (-1, 0), (-6, 0)]),
    (0, 2, [(10**12, 0), (-2 * 10**12, 0), (10**12 - 1, 0)]),
    (-3, 3, [(1, 0), (0, 0), (-5, 0), (0, 0), (4, 0)]),
    (-3, 3, [(1, 0), (0, 0), (-2, 0), (0, 0), (1, 0)]),
    (-3, 3, [(1, 0), (0, 0), (-3, 0), (2, 0)]),
    (-2, 2, [(1, 0), (0, 0), (1, 0)]),
]


def rows():
    x = sp.Symbol("x")
    scale = 10**36
    for lo, hi, balls in CASES:
        description = ",".join(f"{a}:{r}" for a, r in balls)
        for choice in product(*(sorted({a-r, a, a+r}) for a, r in balls)):
            polynomial = sp.Poly.from_list(choice, gens=x)
            intervals = polynomial.intervals(inf=lo, sup=hi, eps=sp.Rational(1, scale**2))
            assert len(intervals) == polynomial.count_roots(lo, hi)
            roots = []
            for (a, b), multiplicity in intervals:
                l, h = sp.floor(a * scale), sp.ceiling(b * scale)
                roots.append(f"{l}e-36:{h}e-36:{multiplicity}")
            print(lo, hi, description, ",".join(map(str, choice)), *roots)


if __name__ == "__main__":
    if sp.__version__ != "1.14.0":
        raise SystemExit("Use SymPy 1.14.0")
    print("# SymPy 1.14.0, closed real root brackets at spacing 1e-36")
    print("# domain lo hi, coefficients center:radius, sample, roots lo:hi:multiplicity")
    rows()
