"""Binary logaddexp enclosures from python-flint 0.9.0 and gmpy2 2.3.2."""

import gmpy2 as g
from flint import arb, ctx


def cases():
    yield (0, 0), (0, 0)
    yield (-1, 0), (-1, 0)
    yield (3, -4), (-5, -3)
    yield (-17, 0), (-18, 0)
    yield (9, 0), (7, 0)
    yield (1, -40), (1, -41)
    yield (1, -367), (-1, -367)
    for n in (1, 2, 3, 4, 10, 80, 88, 89, 100, 104, 709, 745, 746):
        yield (0, 0), (-n, 0)
    for sign in (-1, 1):
        yield (sign, 16), (sign, 16)
        yield (sign, 120), (sign, 120)
        yield (sign * 257, -8), (-100, 0)
    # Adjacent dyadics on each side of -ln(2) cause deep cancellation.
    for k in (53, 400):
        lo = int((arb(2).log() * 2**k).floor().unique_fmpz())
        for n in (lo, lo + 1):
            yield (-n, -k), (-n, -k)


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 1800
    for x, y in cases():
        value = (arb(x).exp() + arb(y).exp()).log()
        b, k = value.mid().man_exp()
        step = int(k) + abs(int(b)).bit_length() - 550
        scaled = value * arb((1, -step))
        lo = scaled.floor().unique_fmpz()
        if lo is None or not lo < scaled < lo + 1:
            raise ArithmeticError(x, y)
        # MPFR has a bounded exponent range. Use the equal-input
        # identity for the two cases whose exponentials are out of range.
        with g.context(precision=1800):
            a, b = [g.mul_2exp(g.mpfr(n), e) for n, e in (x, y)]
            if x[1] == 120:
                assert x == y
                check = a + g.log(2)
            else:
                check = g.log(g.exp(a) + g.exp(b))
            assert int(lo) < g.mul_2exp(check, -step) < int(lo + 1)
        yield dyadic(*x), dyadic(*y), dyadic(int(lo), step), dyadic(int(lo + 1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
