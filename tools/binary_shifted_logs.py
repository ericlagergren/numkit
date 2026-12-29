"""Arb enclosures and MPFR checks for shifted binary logarithms.

Run with python-flint 0.9.0 and gmpy2 2.3.2.
"""

import gmpy2 as g
from flint import arb, ctx


def cases(base):
    for sign in (-1, 1):
        for k in (3, 54, 126, 1022, 1200):
            yield sign, -k
        yield sign * 511, -10
        yield sign * 513, -10
        yield sign * 1021, -10
    yield 1025, -10
    yield 5, -1
    yield 1, 72
    yield 37, 50
    yield 3, -(3 if base == 2 else 1)
    # Straddle a logarithm equal to an integer, including one side
    # whose direction cannot be resolved at the first working precision.
    k = 290 if base == 2 else 90
    for offset in (-2, 0, 1):
        yield base**k + offset, 0
    # More than 250 bits of cancellation in 1+x.
    yield 3 - 2**300, -300


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 1400
    for base in (2, 10):
        for n, e in cases(base):
            x = arb((n, e))
            v = x.log1p() / arb(base).log()
            m, k = v.mid().man_exp()
            step = int(k) + abs(int(m)).bit_length() - 410
            scaled = v * arb((1, -step))
            lo = scaled.floor().unique_fmpz()
            if lo is None or not lo < scaled < lo + 1:
                raise ArithmeticError(base, n, e)
            with g.context(precision=1400):
                t = g.mul_2exp(g.mpfr(n), e)
                check = g.log1p(t) / g.log(base)
                assert int(lo) < g.mul_2exp(check, -step) < int(lo + 1)
            yield base, dyadic(n, e), dyadic(int(lo), step), dyadic(int(lo + 1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
