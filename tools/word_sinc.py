"""Generate directed MPFR and libmpdec cases for normalized sinc on decimal words.

Run python3 -B tools/word_sinc.py > crates/numkit/tests/word_sinc.txt.
"""

import ctypes as c
import decimal as d

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def set_decimal(address, x, side):
    if lib.mpfr_set_str(address, str(x).encode(), 10, side):
        raise ValueError(x)


def endpoint(x, side):
    """Bound sinpi(x)/(pi*x) directly with positive nonintegral decimal x."""
    opposite = DOWN if side == UP else UP
    # At most 70 significant digits. Rounding to 2048 bits cannot
    # cross a half-integer, and exact half-integers are dyadic.
    decreasing = int(x + d.Decimal("0.5")) % 2
    negative = int(x) % 2
    denom = side if negative else opposite
    with real() as a, real() as b, real() as z:
        set_decimal(a, x, opposite if decreasing else side)
        lib.mpfr_sinpi(z, a, side)
        set_decimal(a, x, denom)
        lib.mpfr_const_pi(b, denom)
        lib.mpfr_mul(b, b, a, denom)
        lib.mpfr_div(z, z, b, side)
        if not lib.mpfr_number_p(z):
            raise ArithmeticError(x)
        raw = c.create_string_buffer(224)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 210, z, side)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 210}")


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    unit = d.Decimal(10) ** (1-p)
    huge = d.Decimal(10) ** (p-1)
    for x in map(d.Decimal, [
        "0.5", "1.5", "3.75", "8.125", "4.2", "9.99",
        1-unit/10, 1+unit, 2-unit, 2+unit, 3-unit, 3+unit,
        huge-d.Decimal("0.1"), huge-d.Decimal("0.5"), huge-d.Decimal("1.9"),
        *(f"9E-{p//2+k}" for k in range(4)),
    ]):
        lo, hi = endpoint(x, DOWN), endpoint(x, UP)
        if lo > hi:
            raise ArithmeticError((x, lo, hi))
        fields = []
        for mode in modes:
            a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if a != b or not a.endswith(":288"):
                raise ArithmeticError((x, mode, a, b))
            fields.append(a.split(":")[0])
        print(p, x, *fields)


if __name__ == "__main__":
    with d.localcontext(prec=180):
        for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
            cases(digits, upper)
