"""Generate binary inverse half-turn brackets with MPFR 4.2 and Arb.

Run with python-flint 0.9.0. MPFR evaluates the half-turn functions
directly. Arb divides the angle in radians by a separate enclosure of π.
"""

import decimal as d
from math import isqrt

from flint import arb, ctx

from half_turn import endpoint
from transcendental import DOWN, UP


def cases():
    for sy in (-1, 1):
        for k in (3, 54, 126, 1022, 1200):
            yield "atanpi", (sy, -k), (1, 0)
        for i in (0, 1):
            yield "atanpi", (sy * (0x1921FB54442D18 + i), -177), (1, 0)
        for sx in (-1, 1):
            for m, k, n in [
                (1, -2, 1), (1, -1, 1), (1, 0, 3), (7, 0, 9), (3, 0, 4),
                (2**200 - 1, -201, 1), (2**200 + 1, -201, 1),
                (2**300 - 1, -300, 1), (2**300 + 1, -300, 1),
                (1, -300, 1),
            ]:
                yield "atan2pi", (sy * m, k), (sx * n, 0)
                yield "atan2pi", (sy * n, 0), (sx * m, k)


    # Both sides of the polar diagonal and the half-value shortcut.
    diagonal = isqrt(2**599)
    for op in ("asinpi", "acospi"):
        for sign in (-1, 1):
            for m, k in [
                (1, -1), (1, -2), (3, -2), (7, -3), (1, -54), (1, -300),
                (2**600-1, -600), (2**53-1, -53),
                (2**299-1, -300), (2**299+1, -300),
                (diagonal, -300), (diagonal+1, -300),
                (0x1921FB54442D18, -177), (0x1921FB54442D19, -177),
            ]:
                yield op, (sign*m, k), None
            if op == "asinpi":
                yield op, (sign, -1200), None


def decimal(pair):
    n, e = pair
    return str(d.Decimal(n) * d.Decimal(2)**e)


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 2600
    with d.localcontext(prec=1800):
        for op, y, x in cases():
            a, b = decimal(y), decimal(x) if x is not None else "-"
            lo, hi = [arb(str(endpoint(op, a, b, side))) for side in (DOWN, UP)]
            if op == "asinpi":
                angle = arb(y).asin() / arb.pi()
            elif op == "acospi":
                angle = arb(y).acos() / arb.pi()
            else:
                angle = arb.atan2(arb(y), arb(x)) / arb.pi()
            m, k = angle.mid().man_exp()
            step = int(k) + abs(int(m)).bit_length() - 440
            scale = arb((1, -step))
            lower = (angle * scale).floor().unique_fmpz()
            if lower is None or not lower < lo * scale < angle * scale < hi * scale < lower + 1:
                raise ArithmeticError(op, x, y)
            inputs = [dyadic(*y)]
            if x is not None:
                inputs.append(dyadic(*x))
            yield op, *inputs, dyadic(int(lower), step), dyadic(int(lower+1), step)


if __name__ == "__main__":
    for row in generate():
        print(*row)
