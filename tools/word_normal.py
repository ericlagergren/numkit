"""Directed 2048-bit MPFR and libmpdec references for the standard normal.

Run python3 -B tools/word_normal.py > crates/numkit/tests/word_normal.txt.
"""

import ctypes as c
import decimal as d

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def endpoint(op, source, direction):
    """Inputs are nonnegative. Only the CDF increases with its argument."""
    other = DOWN if direction == UP else UP
    side = direction if op == "cdf" else other
    with real() as x, real() as y:
        if lib.mpfr_set_str(x, source.encode(), 10, side):
            raise ValueError(source)
        if op == "pdf":
            lib.mpfr_sqr(x, x, other)
            lib.mpfr_div_2ui(x, x, c.c_ulong(1), other)
            lib.mpfr_neg(x, x, direction)
            lib.mpfr_exp(x, x, direction)
            lib.mpfr_const_pi(y, other)
            lib.mpfr_mul_2ui(y, y, c.c_ulong(1), other)
            lib.mpfr_sqrt(y, y, other)
            lib.mpfr_div(x, x, y, direction)
        else:
            lib.mpfr_sqrt_ui(y, c.c_ulong(2), direction if op == "sf" else other)
            lib.mpfr_div(x, x, y, side)
            if op == "cdf":
                lib.mpfr_neg(x, x, other)
            lib.mpfr_erfc(x, x, direction)
            lib.mpfr_div_2ui(x, x, c.c_ulong(1), direction)
        return decimal_endpoint(x, direction, op, source)


def decimal_endpoint(x, direction, op, source):
    """Convert a nonzero directed MPFR value outwards."""
    if not lib.mpfr_number_p(x) or not lib.mpfr_sgn(x):
        raise ArithmeticError((op, source))
    raw = c.create_string_buffer(380)
    exponent = c.c_long()
    lib.mpfr_get_str(raw, c.byref(exponent), 10, 360, x, direction)
    return d.Decimal(f"{raw.value.decode()}E{exponent.value - 360}")


def emit(ctx, op, source, endpoint):
    """Check both interval projections in every mode before emitting a row."""
    if ctx.create_decimal(source) != d.Decimal(source):
        raise ValueError((ctx.prec, source))
    lo, hi = (endpoint(op, source, side) for side in (DOWN, UP))
    if lo > hi:
        raise ArithmeticError((op, source, lo, hi))
    fields = []
    for mode in modes:
        left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
        if left != right:
            raise ArithmeticError((op, source, mode, left, right))
        fields.append(left)
    print(ctx.prec, op, source, *fields)


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    common = [
        f"1E-{p + 1}", f"1E-{p}", "0.1", "1", "2.8125", "6.5",
        "7." + "9" * (p - 1), "8", "8." + "0" * (p - 2) + "1",
        "16", "19." + "9" * (p - 2), "20", "24",
    ]
    with d.localcontext(prec=100):
        # Arguments in the subnormal range and on either side of it.
        ln10 = d.Decimal(10).ln()
        edges = [str(ctx.create_decimal((-2 * k * ln10).sqrt())) for k in (
            ctx.Emin + 6, ctx.Emin, ctx.Etiny() + 1, ctx.Etiny() - 1,
        )]
    for op in ("cdf", "sf", "pdf"):
        extra = [] if op == "cdf" else ["32", "100", *edges, "2999.99", "3000"]
        if op == "pdf":
            extra.append("0")
        for source in common + extra:
            emit(ctx, op, source, endpoint)


if __name__ == "__main__":
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cases(digits, upper)
