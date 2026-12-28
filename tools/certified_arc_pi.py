"""Regenerate decimal inverse half-turn witnesses with MPFR and libmpdec."""

import ctypes as c
import decimal as d

from transcendental import DOWN, Real, endpoint, lib, set_decimal, vector


def cases(p, emin, emax, inputs, functions=("asinpi", "acospi")):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        if not 0 < x < 1:
            raise ValueError(x)
        for u in (x, x.copy_negate()):
            for op in functions:
                print(emin, emax, end=" ")
                vector(ctx, op, u)


def neighbors(op, targets, places):
    # Direct functions choose inputs only. Each reference then encloses
    # the inverse function at the selected exact decimal.
    t = Real()
    lib.mpfr_init2(c.byref(t), 1024)
    try:
        with d.localcontext(prec=places):
            for value in targets:
                set_decimal(t, d.Decimal(value), DOWN)
                x = endpoint(op, t, DOWN)
                yield x.next_minus()
                yield x.next_plus()
    finally:
        lib.mpfr_clear(c.byref(t))


if __name__ == "__main__":
    cases(1, 0, 0, ["0.125", "0.5", "0.875"])
    for op in ("sinpi", "cospi"):
        cases(3, -2, 2, neighbors(op, ("0.1245", "0.00995", "0.00005", "0.4995"), 70))
    cases(2, -95, 96, neighbors("sinpi", ("1.25e-70",), 152))
    cases(7, -95, 96, ["1e-95", "1e-101", "1e-102", "0.49999999", "0.50000001"])
    cases(16, -383, 384, ["1e-397", "1e-398"], ("asinpi",))
    cases(16, -383, 384, [
        "0." + "9" * 229, "0." + "9" * 230,
        "0." + "9" * 229 + "83", "0." + "9" * 230 + "34",
    ])
    cases(70, -6143, 6144, ["0.192139", "0.5", "0.963", "1.00123e-100"])
