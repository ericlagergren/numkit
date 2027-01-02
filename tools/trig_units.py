"""Directed MPFR and libmpdec references for a 100,000-place pole offset."""

import ctypes as c
import decimal as d

from half_turn import real
from transcendental import DOWN, UP, lib


def endpoint(tangent, direction):
    # At 90° − δ, cos is sin(πδ/180) and tan is 1/tan(πδ/180).
    # Both sine and tangent increase on this tiny positive interval, and
    # the reciprocal reverses the direction of the tangent bound.
    inner = (UP if direction == DOWN else DOWN) if tangent else direction
    with real() as angle, real() as value:
        if lib.mpfr_set_str(angle, b"1e-100000", 10, inner) != 0:
            raise ValueError("invalid pole offset")
        lib.mpfr_const_pi(value, inner)
        lib.mpfr_mul(angle, angle, value, inner)
        lib.mpfr_div_ui(angle, angle, c.c_ulong(180), inner)
        if tangent:
            lib.mpfr_tan(value, angle, inner)
            lib.mpfr_ui_div(value, c.c_ulong(1), value, direction)
        else:
            lib.mpfr_sin(value, angle, direction)
        digits = c.create_string_buffer(82)
        exponent = c.c_long()
        lib.mpfr_get_str(digits, c.byref(exponent), 10, 80, value, direction)
        return d.Decimal(f"{digits.value.decode()}e{exponent.value - 80}")


if __name__ == "__main__":
    for op in ("cos", "tan"):
        lo, hi = (endpoint(op == "tan", mode) for mode in (DOWN, UP))
        values = []
        for prec, mode in ((24, d.ROUND_FLOOR), (24, d.ROUND_CEILING), (50, d.ROUND_HALF_EVEN)):
            cx = d.Context(prec=prec, rounding=mode)
            a, b = (cx.create_decimal(x) for x in (lo, hi))
            if a != b or not cx.flags[d.Inexact]:
                raise ArithmeticError(f"ambiguous {op} result for {mode}")
            values.append(a)
        print(op, *values)
