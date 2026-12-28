"""Directed 2048-bit MPFR and libmpdec references for erf and erfc.

Run python3 -B tools/word_erf.py > crates/numkit/tests/word_erf.txt.
"""

import decimal as d

from half_turn import real
from transcendental import DOWN, UP, lib
from word_normal import decimal_endpoint, emit


def endpoint(op, source, direction):
    """Use the opposite input side for erfc, which is decreasing."""
    other = DOWN if direction == UP else UP
    with real() as x:
        if lib.mpfr_set_str(x, source.encode(), 10, direction if op == "erf" else other):
            raise ValueError(source)
        getattr(lib, "mpfr_" + op)(x, x, direction)
        return decimal_endpoint(x, direction, op, source)


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    with d.localcontext(prec=100):
        switch = ctx.create_decimal(d.Decimal(32).sqrt())
        ln10 = d.Decimal(10).ln()
        edges = [str(ctx.create_decimal((-k * ln10).sqrt())) for k in (
            ctx.Emin + 6, ctx.Emin, ctx.Etiny() + 1, ctx.Etiny() - 1,
        )]
    common = [
        f"1E-{p + 2}", f"1E-{p + 1}", "0.1", "1", "2.8125",
        str(ctx.next_minus(switch)), str(switch), str(ctx.next_plus(switch)),
        "8", "14." + "9" * (p - 2), "15", "20",
    ]
    for op in ("erf", "erfc"):
        for negative in (False, True):
            if op == "erf":
                extra = [f"1E{ctx.Etiny()}", f"7E{ctx.Etiny()}", f"9E{ctx.Emin - 1}"]
            elif not negative:
                extra = ["32", *edges, "2199.99", "2200"]
            else:
                extra = []
            for value in common + extra:
                source = "-" + value if negative else value
                emit(ctx, op, source, endpoint)


if __name__ == "__main__":
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cases(digits, upper)
