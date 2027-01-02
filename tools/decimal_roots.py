"""Regenerate roots using directed MPFR 4.2 and libmpdec.

Run python3 -B tools/decimal_roots.py > crates/numkit/tests/decimal_roots.txt.
"""

import ctypes as c
import decimal as d
from fractions import Fraction

from transcendental import DOWN, UP, Real, finish, lib, modes


def endpoint(x, degree, direction):
    """A negative degree denotes the reciprocal, decreasing on each branch."""
    value = Real()
    lib.mpfr_init2(c.byref(value), 1024)
    try:
        start = direction if degree > 0 else (UP if direction == DOWN else DOWN)
        if lib.mpfr_set_str(c.byref(value), str(x).encode(), 10, start) != 0:
            raise ValueError(f"invalid MPFR input {x!r}")
        lib.mpfr_rootn_si(c.byref(value), c.byref(value), c.c_long(degree), direction)
        if not lib.mpfr_number_p(c.byref(value)):
            raise ArithmeticError(f"nonfinite root of degree {degree} for {x}")
        digits = c.create_string_buffer(170)
        exponent = c.c_long()
        lib.mpfr_get_str(digits, c.byref(exponent), 10, 160, c.byref(value), direction)
        return d.Decimal(f"{digits.value.decode()}E{exponent.value - 160}")
    finally:
        lib.mpfr_clear(c.byref(value))


def case(ctx, degree, x, exact=None):
    lo, hi = (endpoint(x, degree, r) for r in (DOWN, UP))
    if lo > hi:
        raise ArithmeticError(f"reversed bounds for root of degree {degree} of {x}")
    if exact is not None:
        # Exact midpoint vectors require a separate rational certificate.
        if not lo <= exact <= hi or Fraction(exact) ** degree != Fraction(x):
            raise ArithmeticError(f"invalid exact root certificate for {x} at degree {degree}")
        lo = hi = exact
    fields = []
    for mode in modes:
        left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
        if left != right:
            raise ArithmeticError((degree, x, mode, left, right))
        fields.append(left)
    print(ctx.prec, ctx.Emin, ctx.Emax, degree, x, *fields)


if __name__ == "__main__":
    ctx = d.Context(prec=3, Emin=-2, Emax=2, clamp=1, traps=[])
    with d.localcontext(prec=90):
        for n, target in [
            (5, "1.245"), (3, "-1.255"), (4, "9.995"), (5, "0.009995"),
            (3, "-0.00005"), (4, "999.5"), (-5, "0.3125"), (-3, "-0.3125"),
        ]:
            root = d.Decimal(target)
            x = root ** n
            case(ctx, n, x.next_minus())
            case(ctx, n, x, root)
            case(ctx, n, x.next_plus())
    for n, x in [(2, "2e-14"), (-4, "2e25"), (7, "-3e28"), (-3, "-8.1e-14")]:
        case(ctx, n, x)
    for p in (7, 34, 100):
        ctx = d.Context(prec=p, Emin=-6143, Emax=6144, clamp=1, traps=[])
        for n, x in [(2, "2"), (5, "-17.1234"), (11, "3e-321"), (64, "1.0001")]:
            case(ctx, n, x)
            case(ctx, -n, x)
