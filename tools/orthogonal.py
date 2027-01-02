"""Evaluate exact symbolic polynomials with SymPy 1.14."""
from pathlib import Path

import sympy as sp


def generate():
    x = sp.Symbol("x")
    a = sp.Rational(-1, 3)
    b = sp.Rational(-2, 3)
    for n in (0, 1, 2, 3, 4, 8, 13, 25):
        polys = [
            sp.chebyshevt(n, x),
            sp.chebyshevu(n, x),
            sp.legendre(n, x),
            sp.hermite(n, x),
            sp.hermite_prob(n, x),
            sp.laguerre(n, x),
            sp.assoc_laguerre(n, a, x),
            sp.jacobi(n, a, b, x),
            sp.jacobi(n, sp.Rational(3, 2), sp.Rational(5, 7), x),
        ]
        for value in (sp.Rational(-7, 3), sp.Rational(-1, 9), 0, 1, sp.Rational(5, 4)):
            results = [expr.subs(x, value) for expr in polys]
            yield " ".join(map(str, (n, value, *results))) + "\n"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/orthogonal.txt")
    path.write_text("".join(generate()))
