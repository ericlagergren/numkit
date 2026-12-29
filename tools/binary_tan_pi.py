"""Independent half-turn tangent bounds using python-flint 0.9.0 (Arb)."""

from flint import arb, ctx


def cases():
    for n in (1, -5, 9, 15, 17, 23, 25, 31, 33, -43, 47, 49):
        yield n, -5
    # Pole neighbors and arguments very close to an exact ±1.
    for d in (-1, 1):
        yield 2**4095 + d, -4096
        yield 2**238 + d, -240
        yield 2**200 + 2**100 + d, -101
    # The tiny-angle shortcut begins at e = -46 for 53-bit rounding.
    for e in (-45, -46, -47, -126, -999999999999999999, -1000000000000000100):
        yield 1, e
        yield -1, e


def dyadic(n, e):
    return f"{'-' if n < 0 else ''}0x{abs(n):x}p{e}"


def generate():
    for n, e in cases():
        ctx.prec = max(1400, abs(n).bit_length() + 1100)
        value = arb((n, e)).tan_pi()
        exponent = int((abs(value).log() / arb(2).log()).floor().unique_fmpz()) - 420
        scaled = value * arb((1, -exponent))
        lo = scaled.floor().unique_fmpz()
        if lo is None or not lo < scaled < lo + 1:
            raise ArithmeticError(n, e)
        yield dyadic(n, e), dyadic(int(lo), exponent), dyadic(int(lo + 1), exponent)


if __name__ == "__main__":
    for row in generate():
        print(*row)
