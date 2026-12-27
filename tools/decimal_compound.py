"""Generate integer-period compound growth vectors with MPFR 4.2.

Run python3 -B tools/decimal_compound.py > crates/numkit/tests/compound.txt.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


def endpoint(rate, n, minus_one, direction):
    """Reverse direction for the input to a negative power."""
    a = Real()
    lib.mpfr_init2(c.byref(a), 2048)
    try:
        start = direction if n > 0 else (UP if direction == DOWN else DOWN)
        if lib.mpfr_set_str(c.byref(a), rate.encode(), 10, start) != 0:
            raise ValueError(f"invalid rate: {rate}")
        lib.mpfr_compound_si(c.byref(a), c.byref(a), c.c_long(n), direction)
        if minus_one:
            lib.mpfr_sub_ui(c.byref(a), c.byref(a), c.c_ulong(1), direction)
        if not lib.mpfr_number_p(c.byref(a)):
            raise ArithmeticError(f"nonfinite MPFR result at {rate}, {n}")
        digits = c.create_string_buffer(390)
        exponent = c.c_long()
        lib.mpfr_get_str(digits, c.byref(exponent), 10, 360, c.byref(a), direction)
        return d.Decimal(f"{digits.value.decode()}E{exponent.value - 360}")
    finally:
        lib.mpfr_clear(c.byref(a))


if __name__ == "__main__":
    for p, emin, emax, rate, n in [
        (3, -2, 2, "0.0025", 360),
        (3, -2, 2, "0.005", -360),
        (3, -2, 2, "-0.005", 2300),
        (3, -2, 2, "0.03", 360),
        (3, -2, 2, "0.00000001", 25),
        (7, -95, 96, "-0.99999987654321", -137),
        (7, -95, 96, "-0.99999987654321", 24),
        (7, -95, 96, "0.00000001", 100000000),
        (16, -383, 384, "0.005", 6),
        (16, -383, 384, "-0.005", -36500),
        (16, -383, 384, "0.00000000013", 2147483647),
        (16, -383, 384, "-0.00000000013", -2147483648),
        (34, -6143, 6144, "1e-80", 2147483647),
        (34, -6143, 6144, "-1e-80", -2147483648),
        (34, -6143, 6144, "1e-80", -2147483647),
        (34, -6143, 6144, "-1e-80", 2147483647),
        (90, -999999, 999999, "0.000001", -123456789),
        (90, -999999, 999999, "-0.000001", 123456789),
    ]:
        ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
        for minus_one in (0, 1):
            lo, hi = (endpoint(rate, n, minus_one, r) for r in (DOWN, UP))
            if lo > hi:
                raise ArithmeticError(f"reversed bounds at {rate}, {n}")
            if n == 6:
                # The loan increment is an exact decimal midpoint at p=16.
                with d.localcontext(prec=64):
                    value = (1 + d.Decimal(rate)) ** n - minus_one
                    if not lo <= value <= hi:
                        raise ArithmeticError(f"loan midpoint outside {lo}, {hi}")
                    lo = hi = value
            fields = []
            for mode in modes:
                left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
                if left != right:
                    raise ArithmeticError((p, rate, n, mode, left, right))
                fields.append(left)
            print(p, emin, emax, rate, n, minus_one, *fields)
