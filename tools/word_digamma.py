"""Directed digamma references for BID and DPD words using GNU MPFR.

Run python3 -B tools/word_digamma.py > crates/numkit/tests/word_digamma.txt.
"""

import ctypes as c
import decimal as d

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def bounds(source):
    """Digamma is strictly increasing between consecutive poles."""
    with real() as lo, real() as hi, real() as a, real() as b:
        for t, side in [(lo, DOWN), (hi, UP)]:
            if lib.mpfr_set_str(t, source.encode(), 10, side):
                raise ValueError(source)
        if source.startswith("-"):
            lib.mpfr_floor(a, lo)
            lib.mpfr_floor(b, hi)
            if not lib.mpfr_equal_p(a, b) or lib.mpfr_integer_p(lo) or lib.mpfr_integer_p(hi):
                raise ArithmeticError(source)
        out = []
        for x, y, side in [(lo, a, DOWN), (hi, b, UP)]:
            lib.mpfr_digamma(y, x, side)
            if not lib.mpfr_number_p(y) or not lib.mpfr_sgn(y):
                raise ArithmeticError(source)
            raw = c.create_string_buffer(250)
            exponent = c.c_long()
            lib.mpfr_get_str(raw, c.byref(exponent), 10, 220, y, side)
            out.append(d.Decimal(f"{raw.value.decode()}E{exponent.value - 220}"))
        if out[0] > out[1]:
            raise ArithmeticError(source)
        return out


def near_zero(ctx, mode, x, correction):
    """For extreme powers of ten, round -1/x + ψ(1+x) in one decimal addition."""
    reciprocal = d.Decimal((not x.is_signed(), (1,), -x.adjusted()))
    if x.as_tuple().digits != (1,):
        raise ValueError(x)
    ctx.rounding = mode[reciprocal.is_signed()] if isinstance(mode, tuple) else mode
    ctx.clear_flags()
    z = ctx.add(reciprocal, correction)
    if not ctx.flags[d.Inexact] or not ctx.flags[d.Rounded]:
        raise ArithmeticError(x)
    return f"{z}:{416 if ctx.flags[d.Overflow] else 288}"


def cases(ctx):
    p = ctx.prec
    yield from ("1", "2", "0.1", "0.125", "0.5", "1.25", "-0.001", "-0.1",
                "-0.125", "-0.5", "-1.5", "-2.95", "-12.25", "255.5", "256",
                "256.25", "-256.5", "-257.25", "9876.25", f"1E{ctx.Emax}")
    for pole in ("-0.5", "-1", "-2", "-10"):
        yield str(ctx.next_minus(d.Decimal(pole)))
        yield str(ctx.next_plus(d.Decimal(pole)))
    yield "-" + "9" * (p - 1) + ".5"
    for root in ("1.461632144968362341262659542325721328468196204006446351",
                 "-0.5040830082644554092582693045333024989553851823685798"):
        x = d.Context(prec=min(p, 33), rounding=d.ROUND_FLOOR).create_decimal(root)
        yield str(x)
        yield str(d.Context(prec=min(p, 33)).next_plus(x))
    # 1/2^k has exactly p+1 significant digits, the final one a five.
    k = next(k for k in range(1, 128) if len(str(5**k)) == p + 1)
    e = -151 if p > 7 else -86
    for sign in ("", "-"):
        yield f"{sign}{2**k}E{e - len(str(2**k)) + 1}"
        for exp in (ctx.Etiny(), -ctx.Emax, -ctx.Emax - 1, -74, -75):
            yield f"{sign}1E{exp}"
        if p > 7:
            for exp in (-128, -149, -150, -151):
                yield f"{sign}1E{exp}"
                yield f"{sign}3E{exp}"


if __name__ == "__main__":
    lower, upper = bounds("0.99")[0], bounds("1.01")[1]
    if not -1 < lower < upper < 0:
        raise ArithmeticError((lower, upper))
    for p, emax in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        for source in cases(ctx):
            x = ctx.create_decimal(source)
            if x != d.Decimal(source):
                raise ValueError((p, source))
            extreme = x.adjusted() < -200
            if not extreme:
                lo, hi = bounds(source)
            fields = []
            for mode in modes:
                if extreme:
                    left = near_zero(ctx, mode, x, lower)
                    right = near_zero(ctx, mode, x, upper)
                else:
                    left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
                if left != right:
                    raise ArithmeticError((p, source, mode, left, right))
                fields.append(left)
            print(p, source, *fields)
