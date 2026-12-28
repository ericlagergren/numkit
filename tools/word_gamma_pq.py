"""Regularized gamma P and Q word tests with python-flint 0.9.0 and libmpdec.

Run python3 -B tools/word_gamma_pq.py > crates/numkit/tests/word_gamma_pq.txt.
"""

import decimal as d

from flint import arb, ctx
from transcendental import modes


def subtract(context, mode, x, y):
    """Round a nonnegative difference once, including destination range flags."""
    context.rounding = mode[0] if isinstance(mode, tuple) else mode
    context.clear_flags()
    z = context.subtract(x, y)
    if not context.flags[d.Inexact] or not context.flags[d.Rounded]:
        raise ArithmeticError((x, y))
    flags = 288 + sum(
        1 << bit for condition, bit in [(d.Clamped, 0), (d.Subnormal, 9), (d.Underflow, 10)]
        if context.flags[condition]
    )
    return f"{z}:{flags}"


def bounds(shape, argument):
    """Return pairs (left, right) bracketing each probability by left - right."""
    x = d.Decimal(argument)
    if shape in ("1", "2", "3") and x.adjusted() < -100:
        # For n≤3 and x < 1/2, bound exp(-t) between 1-t and
        # 1-t/2 on [0,x]. The relative loss from x^n/n! lies in [x/4,x].
        with d.localcontext(prec=320, Emin=-10**9, Emax=10**9) as work:
            work.traps[d.Inexact] = True
            y = x ** int(shape) / {"1": 1, "2": 2, "3": 6}[shape]
            yield [(y, x * y), (y, x * y / 4)]
            yield [(d.Decimal(1), y), (d.Decimal(1), y / 2)]
        return
    a, t = arb(shape), arb(argument)
    p = t.gamma_lower(a, regularized=1)
    use_q = p > arb("0.5")
    tail = t.gamma_upper(a, regularized=1) if use_q else p
    if not 0 < tail < 1:
        raise ArithmeticError((shape, argument, tail))
    m, r, e = tail.mid_rad_10exp(220)
    ends = [d.Decimal(f"{n}e{e}") for n in (m-r, m+r)]
    for upper in (False, True):
        if upper == use_q:
            yield [(v, d.Decimal(0)) for v in ends]
        else:
            yield [(d.Decimal(1), v) for v in ends]


def cases(c):
    for a, xs in [
        ("1e-16", ["1e-35", "0.5", "16", "16.125", "100"]),
        ("0.125", ["0.001", "0.5", "1", "16.125", "16.25", "35"]),
        ("0.5", ["0.25", "2", "12", "300", f"1E{c.Etiny()}"]),
        ("1", ["0.125", "1", "17", "18", f"1E{c.Etiny()}"]),
        ("2", ["0.125", "2.75", "19", f"1E{c.Etiny()}"]),
        ("2.5", ["0.125", "2.5", "18.5", "35", "4500000"]),
        ("100.5", ["5", "99", "102", "116.5", "330"]),
        ("256", ["1", "256", "272", "273", "4199999", "4200000"]),
    ]:
        for x in xs:
            yield a, x
    yield "2", "9" * c.prec + f"E{-2 * c.prec - 4}"
    yield "3", f"3E{c.Etiny()}"
    yield "64", f"1E{c.Etiny()}"
    yield "256", f"1E{c.Etiny()}"
    for shape, cutoff in [("0.5", "16.5"), ("128.25", "144.25")]:
        yield shape, str(c.next_minus(d.Decimal(cutoff)))
        yield shape, cutoff
        yield shape, str(c.next_plus(d.Decimal(cutoff)))
    # The upper tail at this point is subnormal for each destination.
    with d.localcontext(prec=40):
        edge = int((c.Emax + 1) * d.Decimal(10).ln())
        yield "1", str(edge)
        yield "1", str(edge + 200)


if __name__ == "__main__":
    ctx.prec = 1024
    for p, emax in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        for a, x in cases(cx):
            if any(cx.create_decimal(z) != d.Decimal(z) for z in (a, x)):
                raise ValueError((p, a, x))
            fields = []
            for pair in bounds(a, x):
                for mode in modes:
                    lo, hi = [subtract(cx, mode, *v) for v in pair]
                    if lo != hi:
                        raise ArithmeticError((p, a, x, mode, lo, hi))
                    fields.append(lo)
            print(p, a, x, *fields)
