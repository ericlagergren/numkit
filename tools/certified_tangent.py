"""Generate directed MPFR and libmpdec references for certified tangent.

Run python3 -B tools/certified_tangent.py > crates/numkit/tests/certified_tangent.txt.
"""

import ctypes as c
import decimal as d

from certified_trig import bounds
from transcendental import DOWN, PI, Real, endpoint, finish, lib, modes, set_decimal


def near_midpoints():
    # Target ties at subnormal, normal, carry and overflow boundaries.
    x = Real()
    lib.mpfr_init2(c.byref(x), 1024)
    try:
        with d.localcontext(prec=70):
            for target in ("0.00005", "0.01", "0.1245", "0.9995", "1.245", "9995"):
                set_decimal(x, d.Decimal(target), DOWN)
                center = endpoint("atan", x, DOWN)
                yield center.next_minus()
                yield center.next_plus()
    finally:
        lib.mpfr_clear(c.byref(x))


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        lo, hi = bounds(x, tangent=True)[2]
        for arg, lower, upper in [
            (x, lo, hi),
            (x.copy_negate(), hi.copy_negate(), lo.copy_negate()),
        ]:
            fields = []
            for mode in modes:
                a, b = finish(ctx, mode, lower), finish(ctx, mode, upper)
                if a != b:
                    raise ArithmeticError((arg, mode, a, b))
                fields.append(a)
            print(emin, emax, p, arg, *fields)


if __name__ == "__main__":
    cases(1, 0, 0, ["0.001", "0.5", "1", "1.57", "1.58", "3", "4.7"])
    cases(3, -2, 3, near_midpoints())
    with d.localcontext(prec=100):
        tie = d.Decimal("1.234565e-20")
        cases(6, -20, 20, [
            tie, tie - d.Decimal("1e-55"), tie - d.Decimal("1e-90"),
            "1e-20", "1e-25", "1.5e-25", "3e-60",
        ])
    with d.localcontext(prec=65):
        axes = [PI * k / 2 for k in (1, 2, 3, 4, 5, 12345)]
        close = [y for x in axes for y in (x.next_minus(), x.next_plus())]
        cases(7, -10, 10, close)
        cases(16, -383, 384, close)
    cases(34, -6143, 6144, [
        "1e32840", "1e32841", "1e100001", "1e1572864",
        "5663070068480535443168035392373115737729416826353876955399358661382106e33000",
    ])
    cases(80, -6143, 6144, ["0.125", "0.5", "0.99", "1.25", "2", "10", "1e200"])
