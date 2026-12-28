"""References for BID/DPD regularized beta and its complement.

Run python3 -B tools/word_beta.py > crates/numkit/tests/word_beta.txt.
Requires python-flint 0.9.0.
"""

import decimal as d
from fractions import Fraction
from math import comb

from flint import arb, ctx
from transcendental import finish, modes
from word_gamma_pq import subtract


def integral(x, a, b):
    """Integrate the polynomial density term by term over the rationals."""
    x = Fraction(x)
    y = sum(
        (-1)**j * comb(b - 1, j) * x**(a+j) / (a+j)
        for j in range(b)
    )
    return y * a * comb(a+b-1, a)


def reference(cx, x, a, b):
    if a.isdigit() and b.isdigit():
        tail = integral(x, int(a), int(b))
        with d.localcontext(prec=350) as work:
            work.traps[d.Inexact] = True
            for rational in (tail, 1-tail):
                value = d.Decimal(rational.numerator) / d.Decimal(rational.denominator)
                for mode in modes:
                    yield finish(cx, mode, value)
        return
    # For x near one evaluate the reflected integral at the exact 1-x.
    t = d.Decimal(x)
    flip = t > d.Decimal("0.5")
    if flip:
        with d.localcontext(prec=100):
            t = 1-t
        a, b = b, a
    direct = arb(str(t)).beta_lower(arb(a), arb(b), regularized=1)
    if not 0 < direct < 1:
        raise ArithmeticError((x, a, b, direct))
    if direct > arb("0.5"):
        direct = 1-direct
        flip = not flip
    m, r, e = direct.mid_rad_10exp(230)
    ends = [d.Decimal(f"{v}e{e}") for v in (m-r, m+r)]
    for upper in (False, True):
        for mode in modes:
            if upper == flip:
                lo, hi = [finish(cx, mode, v) for v in ends]
            else:
                lo, hi = [subtract(cx, mode, d.Decimal(1), v) for v in ends]
            if lo != hi or lo.endswith(":0"):
                raise ArithmeticError((cx.prec, x, a, b, mode, lo, hi))
            yield lo


def cases(cx):
    for x, a, b in [
        ("0.00001", "64", "1"), ("0.99999", "1", "64"),
        ("0.3", "2", "3"), ("0.1250", "1", "4"), ("0.5", "32", "33"),
        ("0.9375", "17", "48"), ("0.00001", "1", "60"), ("0.00001", "60", "1"),
        ("0.1000", "0.5", "1"), ("0.9", "1", "0.5"),
        ("0.25", "0.125", "2.5"), ("0.75", "2.5", "0.125"),
        ("0.999", "5.5", "40.5"), ("0.001", "40.5", "5.5"),
        ("0.5", "1e-16", "64"), ("0.5", "64", "1e-16"),
        ("0.499", "63.5", "64"), ("0.501", "64", "63.5"),
        ("0.375", "1e-16", "1e-16"), ("0.5", "1", "1.5"),
    ]:
        yield x, a, b
    for a, b in [("0.5", "0.5"), ("1.5", "64"), ("1e-16", "64")]:
        yield f"1e{cx.Etiny()}", a, b
        yield str(cx.next_minus(d.Decimal(1))), a, b
    # I_x(2,1) = x². Force p+1 significant digits ending in 5.
    width = cx.prec // 2 + 1
    first = "4" if cx.prec % 2 else "2"
    yield "0." + first + "0" * (width - 2) + "5", "2", "1"
    for step in (cx.next_minus, cx.next_plus):
        yield str(step(d.Decimal("0.5"))), "0.5", "0.5"
        yield str(step(d.Decimal("0.0625"))), "0.25", "1"
        yield "0.25", str(step(d.Decimal(1))), "1"


if __name__ == "__main__":
    ctx.prec = 1024
    for p, emax in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        for x, a, b in cases(cx):
            if any(cx.create_decimal(z) != d.Decimal(z) for z in (x, a, b)):
                raise ValueError((p, x, a, b))
            print(p, x, a, b, *reference(cx, x, a, b))
