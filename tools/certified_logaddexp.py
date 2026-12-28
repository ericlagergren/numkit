"""Regenerate certified_logaddexp.txt using directed MPFR and libmpdec."""

import ctypes as c
import decimal as d

from stable_logs import pair
from transcendental import DOWN, UP, Real, endpoint, finish, lib, modes, set_decimal


def cases(p, emin, emax, values):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for a, b in values:
        print(emin, emax, end=" ")
        pair(ctx, a, b)


def around(targets):
    # The two inputs differ by 1.25. Simultaneously translating them
    # by a small amount translates the answer by the same amount.
    with d.localcontext(prec=160):
        step = d.Decimal("1.25")
        offset = (1 + (-step).exp()).ln()
        for target in map(d.Decimal, targets):
            center = target - offset
            with d.localcontext(prec=92):
                lo = (+center).next_minus()
                hi = (+center).next_plus()
            for x in (lo, hi):
                yield str(x), str(x - step)


def zero_tail(value, direction):
    # For x = 0, use MPFR log1p to avoid rounding away exp(y) at one.
    t = Real()
    lib.mpfr_init2(c.byref(t), 2048)
    try:
        set_decimal(t, value, direction)
        lib.mpfr_exp(c.byref(t), c.byref(t), direction)
        return endpoint("log1p", t, direction)
    finally:
        lib.mpfr_clear(c.byref(t))


if __name__ == "__main__":
    cases(1, 0, 0, [
        ("0", "-0"), ("-1", "-1"), ("9", "9"), ("-10", "-10"),
        ("10.01", "-1"), ("-0.5001", "-100"),
    ])
    cases(3, -2, 2, around([
        "-0.1245", "1.245", "0.00995", "-0.00995", "0.00005",
        "-0.00005", "999.5", "-999.5",
    ]))
    cases(16, -383, 384, around(["0", "1.2345678901234565", "-1.5e-46"]))
    with d.localcontext(prec=94):
        m = -d.Decimal(2).ln()
        cases(16, -383, 384, [(x, x) for x in (m.next_minus(), m.next_plus())])
    cases(16, -383, 384, [
        ("0", "-230"), ("1.25", "-200"), ("-1.25", "-200"),
        ("10000", "9999.75"), ("-10000", "-10000"),
        ("999999.99", "999998"), ("-1e-100", "-230.25"),
        ("-1e-383", "-882.1"), ("0", "-916.76"),
    ])
    cases(70, -6143, 6144, [
        ("-1e-400", "-921"), ("0", "-1000"), ("1e-500", "-500"),
        ("-0.12", "0.3456789"), ("-234567", "-234567.89"),
    ])
    work = d.Context(prec=23, Emin=-9999999, Emax=9999999, clamp=1, traps=[])
    for y in ("-12345.678", "-1000000.5"):
        lower, upper = zero_tail(y, DOWN), zero_tail(y, UP)
        fields = []
        for mode in modes:
            lhs, rhs = finish(work, mode, lower), finish(work, mode, upper)
            if lhs != rhs:
                raise ArithmeticError((y, mode, lhs, rhs))
            fields.append(lhs)
        print(work.Emin, work.Emax, work.prec, "logaddexp", "-0", y, *fields)
