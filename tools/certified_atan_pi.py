"""Regenerate certified_atan_pi.txt using direct MPFR atan2pi bounds."""

import ctypes as c
import decimal as d

from half_turn import exact, real
from transcendental import DOWN, UP, Real, endpoint, finish, lib, modes, set_decimal


def angle(y, x, side):
    # Exact dyadic x. With x < 0 the derivative with respect to y
    # changes sign. All inputs have definite nonzero sign.
    with real() as a, real() as b, real() as z:
        exact(b, str(x))
        arg = side if x > 0 else (DOWN if side == UP else UP)
        if lib.mpfr_set_str(a, str(y).encode(), 10, arg):
            raise ValueError(y)
        lib.mpfr_atan2pi(z, a, b, side)
        text = c.create_string_buffer(170)
        exponent = c.c_long()
        lib.mpfr_get_str(text, c.byref(exponent), 10, 160, z, side)
        return d.Decimal(f"{text.value.decode()}E{exponent.value - 160}")


def cases(p, emin, emax, pairs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for a, b in pairs:
        for y in (d.Decimal(a), d.Decimal(a).copy_negate()):
            for x in (d.Decimal(b), d.Decimal(b).copy_negate()):
                lo, hi = angle(y, x, DOWN), angle(y, x, UP)
                fields = []
                for mode in modes:
                    left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
                    if left != right:
                        raise ArithmeticError((y, x, mode, left, right))
                    fields.append(left)
                print(emin, emax, p, y, x, *fields)


def neighbors(targets, precision):
    # The inverse is used only for selecting decimal test inputs.
    raw = Real()
    lib.mpfr_init2(c.byref(raw), 1024)
    try:
        with d.localcontext(prec=precision):
            for target in targets:
                set_decimal(raw, d.Decimal(target), DOWN)
                center = endpoint("tanpi", raw, DOWN)
                yield center.next_minus(), 1
                yield center.next_plus(), 1
    finally:
        lib.mpfr_clear(c.byref(raw))


if __name__ == "__main__":
    cases(1, 0, 0, [("0.1", 1), (3, 2), (1, 2), (2, 1)])
    cases(3, -2, 2, neighbors(("0.1245", "0.2495", "0.00995", "0.00005"), 80))
    cases(2, -95, 96, neighbors(("1.25e-70",), 152))
    with d.localcontext(prec=91):
        for x in map(d.Decimal, ("0.5", "1", "3")):
            cases(16, -383, 384, [(x.next_minus(), x), (x.next_plus(), x)])
    cases(7, -95, 96, [
        ("1e-95", 1), ("1e-101", 1), ("1e-102", 1),
        ("0.125", "0.25"), ("1e100", "0.125"),
    ])
    cases(70, -6143, 6144, [("0.125", 1), ("3.912", 8), ("1e-100", 7)])
