"""Dyadic bounds for binary rational powers, python-flint 0.9.0 and gmpy2 2.3.2."""

from math import gcd

import gmpy2 as g
from flint import arb, ctx


def cases():
    for n in (2, 3, 4, 5, 9, 10, 25, 26, 54, 55, 114, 115, 258, 259, 2**32 - 1):
        for m in (1, -1):
            yield (-3 if n % 2 else 3), -2, m, n
    for m, n in (
        (4, 6), (-5, 7), (5, 3), (8, 10), (13, 7), (2**31 - 1, 2**32 - 1),
        (-(2**31), 2**32 - 1), (2**31 - 1, 1), (-(2**31), 1),
    ):
        yield -7, -3, m, n
    for sign in (-1, 1):
        yield 2**401 + sign, -401, 1, 2**32 - 1
        yield 1, sign * 2**29, -1, 2**32 - 1


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 1200
    for a, e, m, n in cases():
        d = gcd(m, n)
        assert a > 0 or (n // d) % 2
        value = arb((abs(a), e)).root(n) ** m
        if a < 0 and (m // d) % 2:
            value = -value
        # Strict 550-significant-bit bounds, independent of result magnitude.
        b, k = value.mid().man_exp()
        step = int(k) + abs(int(b)).bit_length() - 550
        scaled = value * arb((1, -step))
        lo = scaled.floor().unique_fmpz()
        if lo is None or not lo < scaled < lo + 1:
            raise ArithmeticError(a, e, m, n)
        # MPFR rootn takes an unsigned degree. For reciprocal roots
        # of powers of two the reciprocal input is exact.
        if m == 1 or (m == -1 and a == 1):
            with g.context(precision=800):
                x = g.mul_2exp(g.mpfr(a), m * e)
                check = g.mul_2exp(g.rootn(x, n), -step)
                assert int(lo) < check < int(lo + 1)
        yield dyadic(a, e), m, n, dyadic(int(lo), step), dyadic(int(lo + 1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
