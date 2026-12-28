"""Generate BID and DPD logaddexp references by directed 2048-bit MPFR.

Run python3 -B tools/word_logaddexp.py > crates/numkit/tests/word_logaddexp.txt.
"""

import ctypes as c
import decimal as d

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def load(address, x, side):
    if lib.mpfr_set_str(address, str(x).encode(), 10, side):
        raise ValueError(x)


def endpoint(a, b, side):
    """Enclose a + log1p(exp(b - a)), rounding each occurrence of a separately."""
    opposite = DOWN if side == UP else UP
    with real() as x, real() as y:
        load(x, a, opposite)
        load(y, b, side)
        lib.mpfr_sub(y, y, x, side)
        lib.mpfr_exp(y, y, side)
        lib.mpfr_log1p(y, y, side)
        load(x, a, side)
        lib.mpfr_add(y, x, y, side)
        if not lib.mpfr_number_p(y):
            raise ArithmeticError((a, b))
        raw = c.create_string_buffer(224)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 210, y, side)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 210}")


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    tiny = 2 - emax - p
    half = -ctx.ln(d.Decimal(2))
    gap = ctx.create_decimal(tiny * d.Decimal(10).ln())
    small = "1E-80" if p == 7 else "1E-200"
    pairs = [
        ("0", "0"), ("-1", "-1"), ("-0.75", "-0.75"),
        (half, half), (ctx.next_plus(half), half), (ctx.next_minus(half), half),
        ("-10", "-12.3"), ("30", "12.5"), ("-1200", "-1350"),
        (small, "-" + small), ("1", "-" + small),
        ("0", "-3999999"), ("0", "-4000000"), ("0", "-4000001"),
        (f"-1E{p}", f"-1E{p}"), (f"-1E{p+1}", f"-1E{p+1}"),
        (f"1E{p}", f"1E{p}"), (f"1E{p+1}", f"1E{p+1}"),
    ]
    for b in [ctx.next_minus(gap), gap, ctx.next_plus(gap)]:
        for a in ["0", f"1E{tiny}", f"-1E{tiny}"]:
            pairs.append((a, b))
    for x, y in pairs:
        a, b = sorted((d.Decimal(x), d.Decimal(y)), reverse=True)
        if a != ctx.create_decimal(a) or b != ctx.create_decimal(b):
            raise ArithmeticError((p, a, b))
        lo, hi = endpoint(a, b, DOWN), endpoint(a, b, UP)
        if lo > hi:
            raise ArithmeticError((a, b, lo, hi))
        fields = []
        for mode in modes:
            left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if left != right:
                raise ArithmeticError((a, b, mode, left, right))
            fields.append(left)
        print(p, a, b, *fields)


def cancellation():
    """Verify a 70-digit witness that loses over a hundred places."""
    c = d.Decimal(2).ln().quantize(d.Decimal("1e-70"), rounding=d.ROUND_CEILING)
    h = (2 * (c - d.Decimal(2).ln())).sqrt().quantize(d.Decimal("1e-70"))
    a, b = -c + h, -c - h
    lo, hi = endpoint(a, b, DOWN), endpoint(a, b, UP)
    if not d.Decimal("7.75e-108") < lo <= hi < d.Decimal("7.76e-108"):
        raise ArithmeticError((a, b, lo, hi))


if __name__ == "__main__":
    with d.localcontext(prec=240):
        cancellation()
        for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
            cases(digits, upper)
