"""Arb enclosures and MPFR checks for shifted binary exponentials.

Run with python-flint 0.9.0 and gmpy2 2.3.2.
"""

import gmpy2 as g
from flint import arb, ctx


def cases(base):
    for sign in (-1, 1):
        for k in (1, 5, 6, 54, 126, 1022, 1200):
            yield sign, -k
        yield sign * 31, -10
        yield sign * 33, -10
        yield sign * 3, -1
        yield sign * 255, -1
        for delta in (-1, 1):
            yield sign * (2**300 + delta), -300
    yield 511, -1
    yield 2047, -1
    if base == 10:
        for n in (1, 2, 37, 120):
            yield -n, 0


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 1600
    for base in (2, 10):
        for n, e in cases(base):
            x = arb((n, e))
            v = (x * arb(base).log()).expm1()
            m, k = v.mid().man_exp()
            step = int(k) + abs(int(m)).bit_length() - 550
            scaled = v * arb((1, -step))
            lo = scaled.floor().unique_fmpz()
            if lo is None or not lo < scaled < lo + 1:
                raise ArithmeticError(base, n, e)
            with g.context(precision=1600):
                t = g.mul_2exp(g.mpfr(n), e)
                check = g.expm1(t * g.log(base))
                assert int(lo) < g.mul_2exp(check, -step) < int(lo + 1)
            yield base, dyadic(n, e), dyadic(int(lo), step), dyadic(int(lo + 1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
