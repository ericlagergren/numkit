"""Regenerate stable_logs.txt with directed MPFR 4.2 and libmpdec."""

import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, endpoint, finish, lib, modes, set_decimal, vector


def logsum(a, b, direction):
    """Independent formula ln(exp(a) + exp(b)) at high precision."""
    x, y = Real(), Real()
    for v in (x, y):
        lib.mpfr_init2(c.byref(v), 2048)
    try:
        for v, value in [(x, a), (y, b)]:
            set_decimal(v, value, direction)
            lib.mpfr_exp(c.byref(v), c.byref(v), direction)
        lib.mpfr_add(c.byref(x), c.byref(x), c.byref(y), direction)
        return endpoint("log", x, direction)
    finally:
        for v in (x, y):
            lib.mpfr_clear(c.byref(v))


def pair(ctx, a, b):
    lo = logsum(a, b, DOWN)
    hi = logsum(a, b, UP)
    fields = []
    for mode in modes:
        lower, upper = finish(ctx, mode, lo), finish(ctx, mode, hi)
        if lower != upper:
            raise ArithmeticError((a, b, mode, lower, upper))
        fields.append(lower)
    print(ctx.prec, "logaddexp", a, b, *fields)


def cases():
    for p, emax in [(3, 3), (16, 384), (50, 6144)]:
        ctx = d.Context(prec=p, Emax=emax, Emin=1-emax, clamp=1, traps=[])
        for op in ("log2p1", "log10p1", "exp2m1", "exp10", "exp10m1"):
            for x in ("0.125", "-0.875", "1e-100", "-1e-100"):
                vector(ctx, op, d.Decimal(x))
            if p == 16 and op.startswith("log"):
                for x in ("-0." + "9" * 80 + "7", "1e100"):
                    vector(ctx, op, d.Decimal(x))
            if p == 3 and op.startswith("exp"):
                for x in ("23.25", "-23.25"):
                    vector(ctx, op, d.Decimal(x))
        for a, b in [("1.25", "-2.5"), ("0", "-100"), ("-100", "-99")]:
            pair(ctx, a, b)
        if p == 16:
            with d.localcontext(prec=90):
                x = -d.Decimal(2).ln()
                for near in (x.next_plus(), x.next_minus()):
                    pair(ctx, str(near), str(near))
            pair(ctx, "10000", "9999.75")
            pair(ctx, "-1e-100", "-230.25")


if __name__ == "__main__":
    cases()
