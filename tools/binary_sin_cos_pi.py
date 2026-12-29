"""Check binary sine and cosine in half-turns with MPFR 4.2 and Arb (python-flint 0.9.0)."""

import decimal as d

from flint import arb, ctx

from binary_tan_pi import dyadic
from half_turn import endpoint
from transcendental import DOWN, UP


def cases(cosine):
    for n in (1, 7, 8, 9, 15, 17, 23, 25, 31, 33, 49, 63, -5, -27):
        yield n, -5
    # At 53 bits the sparse bound starts at adjusted exponent −46.
    for e in (-45, -46, -47, -126):
        yield 1, e
        yield -1, e
    if not cosine:
        for e in (-1022, -1200):
            yield 1, e
            yield -1, e
    # πf is above 2^-24 but sin(πf) is below it.
    n = int((arb(2**72)/arb.pi()).ceil().unique_fmpz())
    for sign in (-1, 1):
        yield sign * (2**95-n if cosine else n), -96
    # Both sides of an exact grid point or midpoint. Reflection about
    # 1/2 also exercises cancellation before evaluating a small cosine.
    for p in (8, 53, 113):
        digits = 4*p + 64
        for j in (0, 1):
            target = arb((2**p + j, -2*p-9))
            lower = int((target.asin() / arb.pi() * 2**digits).floor().unique_fmpz())
            for n in (lower, lower+1):
                m = 2**(digits-1) - n if cosine else n
                yield m, -digits
                yield -m, -digits


def generate():
    ctx.prec = 2400
    with d.localcontext(prec=1800):
        for op in ("sinpi", "cospi"):
            for n, e in cases(op == "cospi"):
                a = str(d.Decimal(n) * d.Decimal(2)**e)
                lo, hi = [arb(str(endpoint(op, a, "-", side))) for side in (DOWN, UP)]
                x = arb((n, e))
                y = x.sin_pi() if op == "sinpi" else x.cos_pi()
                m, k = y.mid().man_exp()
                step = int(k) + abs(int(m)).bit_length() - 440
                scale = arb((1, -step))
                q = (y*scale).floor().unique_fmpz()
                if q is None or not q < lo*scale < y*scale < hi*scale < q+1:
                    raise ArithmeticError(op, n, e)
                yield op, dyadic(n, e), dyadic(int(q), step), dyadic(int(q+1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
