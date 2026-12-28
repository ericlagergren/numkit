"""Generate rational power references with directed 2048-bit MPFR and libmpdec.

Run python3 -B tools/word_ratio.py > crates/numkit/tests/word_ratio.txt.
"""

import ctypes as c
import decimal as d
import math

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def endpoint(x, m, n, direction):
    """Take a positive real root, raise it to a signed power and restore the sign."""
    common = math.gcd(m, n)
    m, n = m // common, n // common
    if x < 0 and n % 2 == 0:
        raise ValueError((x, m, n))
    negative = x < 0 and m % 2 == 1
    other = DOWN if direction == UP else UP
    root_side = other if negative != (m < 0) else direction
    power_side = other if negative else direction
    with real() as z:
        if lib.mpfr_set_str(z, str(x.copy_abs()).encode(), 10, root_side):
            raise ValueError(x)
        lib.mpfr_rootn_ui(z, z, c.c_ulong(n), root_side)
        lib.mpfr_pow_si(z, z, c.c_long(m), power_side)
        if negative:
            lib.mpfr_neg(z, z, direction)
        if not lib.mpfr_number_p(z):
            raise ArithmeticError((x, m, n))
        raw = c.create_string_buffer(224)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 210, z, direction)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 210}")


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    high = 2**31 - 1
    low = -(2**31)
    large = 2**32 - 1
    for source, m, n in [
        ("2", 5, 2), ("-2.1", 10, 6), ("-0.75", -7, 5), ("-2", 4, 7),
        ("1.00001", -13, 8), ("9.7", -21, 19), ("27", -2, 3),
        ("-2", high, large), ("-2", low, large), ("3.4", low, 2**31 - 1),
        ("0." + "9" * p, 1, large), ("1." + "0" * (p - 2) + "1", -1, large),
        ("-0." + "9" * p, high, large), ("1." + "0" * (p - 2) + "1", low, 3),
        (f"2E{emax}", 3, 2), (f"-2E{emax}", 5, 3),
        (f"3E{2 * ctx.Emin // 3}", 3, 2), (f"2E{2 * ctx.Etiny() // 3}", 3, 2),
        (f"-7E{ctx.Etiny()}", 5, 3), (f"-7E{emax}", -5, 3),
    ]:
        x = d.Decimal(source)
        if ctx.create_decimal(x) != x:
            raise ValueError((p, source))
        lo, hi = (endpoint(x, m, n, side) for side in (DOWN, UP))
        if lo > hi:
            raise ArithmeticError((x, m, n, lo, hi))
        fields = []
        for mode in modes:
            left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if left != right:
                raise ArithmeticError((x, m, n, mode, left, right))
            fields.append(left)
        print(p, source, m, n, *fields)


if __name__ == "__main__":
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cases(digits, upper)
