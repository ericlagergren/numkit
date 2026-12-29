"""Independent normalized sinc bounds using python-flint 0.9.0 (Arb)."""

from flint import arb, ctx


def cases():
    for n in (1, -5, 8, 15, 16, 17, 24, 31, 33, -43, 47, 48, 49, 63):
        yield n, -5
    # Both sides of one or a much larger integer, half turns, tiny x.
    for k in (20, 100, 240):
        for d in (-1, 1):
            yield 2**k + d, -k
            yield 2 ** (k + 61) + d, -k
    # Straddle the tiny shortcut and nearest rounding transition at 53 bits.
    for e in (-29, -28, -27):
        yield 1, e
    yield 1, -126
    yield 3, -64
    yield -(2**200 + 3), -1


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    ctx.prec = 1600
    for n, e in cases():
        x = arb((n, e))
        value = x.sinc_pi()
        # Verify an enclosure narrower than one unit on the 880-bit grid.
        scaled = value * 2**880
        lo = scaled.floor().unique_fmpz()
        if lo is None or not lo < scaled < lo + 1:
            raise ArithmeticError(n, e)
        yield dyadic(n, e), dyadic(int(lo), -880), dyadic(int(lo + 1), -880)


if __name__ == "__main__":
    for row in generate():
        print(*row)
