"""Arb enclosures and MPFR checks for the direct binary power of ten.

Run with python-flint 0.9.0 and gmpy2 2.3.2.
"""

import gmpy2 as g
from flint import arb, ctx

from binary_shifted_exps import cases, dyadic


def inputs():
    for n, e in cases(10):
        if e >= -500:
            yield n, e
    for sign in (-1, 1):
        for k in (13, 14, 58, 59, 262, 263, 500):
            yield sign, -k

    # Straddle a grid point, midpoint, and underflow or overflow
    # thresholds. Every argument is a dyadic with at most 461 bits.
    limit = 10**18 - 1
    for e in (-limit - 257, -limit, -1075, -1022, -150, -126, 128, 1024, limit, limit+1):
        target = e * arb(2).log() / arb(10).log()
        n = int((target * 2**400).floor().unique_fmpz())
        yield n, -400
        yield n + 1, -400
    for p in (8, 53, 113, 257):
        for j in (1, 2):
            target = arb((2**p + j, -p)).log() / arb(10).log()
            n = int((target * 2**400).floor().unique_fmpz())
            yield n, -400
            yield n + 1, -400


def generate():
    ctx.prec = 1600
    for n, e in inputs():
        v = arb(10) ** arb((n, e))
        m, k = v.mid().man_exp()
        step = int(k) + abs(int(m)).bit_length() - 550
        scaled = v * arb((1, -step))
        lo = scaled.floor().unique_fmpz()
        if lo is None or not lo < scaled < lo + 1:
            raise ArithmeticError(n, e)
        with g.context(precision=1600):
            t = g.mul_2exp(g.mpfr(n), e)
            if abs(step) < 10**8:
                check = g.mul_2exp(g.exp10(t), -step)
            else:
                # Keep the exponent in range even in MPFR's default context.
                check = g.exp(t * g.log(10) - step * g.log(2))
            assert int(lo) < check < int(lo + 1)
        yield "exp10", dyadic(n, e), dyadic(int(lo), step), dyadic(int(lo + 1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
