"""Enclose large-phase Bessel functions with gmpy2 2.3.2 and GNU MPFR 4.2.2."""

import gmpy2 as g


def generate():
    for k, e in [(1, 262143), (3, 262141)]:
        for op in [g.j0, g.j1, g.y0, g.y1]:
            ends = []
            for mode in (g.RoundDown, g.RoundUp):
                with g.context(precision=320, round=mode):
                    y = op(g.mul_2exp(g.mpfr(k), e))
                    n, d = y.as_integer_ratio()
                    ends.append((n * 10**39530, d))
            (a, b), (c, d) = ends
            z = a // b
            if not (z * b < a and a * d <= c * b and c < (z + 1) * d):
                raise ArithmeticError(k, e, op)
            yield f"{k} {e} {op.__name__} {z}e-39530 {z+1}e-39530"


if __name__ == "__main__":
    print("\n".join(generate()))
