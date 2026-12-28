"""Generate exact and directed MPFR references for compound increments.

Run python3 -B tools/word_increment.py > crates/numkit/tests/word_increment.txt.
"""

import decimal as d

from decimal_compound import endpoint
from transcendental import DOWN, UP, finish, modes


def exact(ctx, rate, n):
    """Build the power exactly, including its preferred decimal quantum."""
    with d.localcontext(prec=3000) as work:
        work.traps[d.Inexact] = True
        power = (1 + d.Decimal(rate)) ** abs(n)
        if n > 0:
            value = power - 1
            return [finish(ctx, mode, value) for mode in modes]
        numerator = 1 - power
    fields = []
    for mode in modes:
        ctx.rounding = mode[numerator < 0] if isinstance(mode, tuple) else mode
        ctx.clear_flags()
        value = ctx.divide(numerator, power)
        flags = sum(
            1 << bit for flag, bit in [
                (d.Inexact, 5), (d.Rounded, 8), (d.Clamped, 0), (d.Overflow, 7),
                (d.Subnormal, 9), (d.Underflow, 10),
            ] if ctx.flags[flag]
        )
        fields.append(f"{value}:{flags}")
    return fields


def directed(ctx, rate, n):
    """Enclose the increment at the two extremes of the i32 count range."""
    lo, hi = (endpoint(rate, n, True, side) for side in (DOWN, UP))
    fields = []
    for mode in modes:
        left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
        if left != right:
            raise ArithmeticError((rate, n, mode, left, right))
        fields.append(left)
    return fields


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    pairs = [
        ("0.005", 6), ("1.00000", 2), ("-0.20", -3), ("0.25", -1),
        ("3.00", -2), ("-0.6", -3), ("-0.999999", -11), ("0.125", -3),
        ("0.00125", 24), ("-0.00125", 24), ("0.0025", -36),
        ("1E60", -3), ("1E60", 4), ("1E-75", 2), ("1E-75", -1),
        ("1." + "7" * (p - 1), 3), ("9" * p + f"E-{p+7}", -2),
    ]
    for rate, n in pairs:
        if ctx.create_decimal(rate) != d.Decimal(rate):
            raise ValueError((p, rate))
        print(p, rate, n, *exact(ctx, rate, n))
    for rate in ["1E-8", "-1E-8", "1E-80", "-1E-80"]:
        for n in [-(2**31), 2**31 - 1]:
            print(p, rate, n, *directed(ctx, rate, n))


if __name__ == "__main__":
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cases(digits, upper)
