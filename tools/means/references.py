"""Generate directed decimal mean projections with 2048-bit MPFR."""

import ctypes as c
import decimal as d
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from half_turn import real
from transcendental import DOWN, UP, lib

N = 64
OPS = ("geometric", "harmonic", "agm")


def bound(op, x, y, side):
    """Enclose all three positive means by monotonicity at each step."""
    with real() as a, real() as b, real() as z:
        for v, value in ((a, x), (b, y)):
            if lib.mpfr_set_str(v, str(value).encode(), 10, side):
                raise ValueError(value)
        if op == "geometric":
            lib.mpfr_mul(z, a, b, side)
            lib.mpfr_sqrt(z, z, side)
        elif op == "harmonic":
            other = UP if side == DOWN else DOWN
            lib.mpfr_ui_div(a, c.c_ulong(1), a, other)
            lib.mpfr_ui_div(b, c.c_ulong(1), b, other)
            lib.mpfr_add(z, a, b, other)
            lib.mpfr_ui_div(z, c.c_ulong(2), z, side)
        else:
            lib.mpfr_agm(z, a, b, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((op, x, y))
        digits = c.create_string_buffer(512)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def rows():
    for gap in (0, 150):
        for op in OPS:
            for i in range(N):
                a = 2200001 + 2*((20331*i + 145) % 149999)
                b = 4400001 + 2*((7351*i + 74139) % 149999)
                x = d.Decimal(f"{a}E{-6-gap}")
                y = d.Decimal(f"{b}E-6")
                lo, hi = (bound(op, x, y, side) for side in (DOWN, UP))
                for p in (38, 77):
                    with d.localcontext(prec=p, rounding=d.ROUND_HALF_EVEN):
                        z = +lo
                        if lo > hi or z != +hi or lo <= z <= hi:
                            raise ArithmeticError((p, op, x, y, lo, hi))
                        scale = -z.as_tuple().exponent
                        coeff = int(z.scaleb(scale))
                        limit = 2**(127 if p == 38 else 255)-1
                        # Even a downward half-unit error leaves the next
                        # scale's coefficient at least 10*coeff - 5.
                        if not coeff <= limit < coeff*10 - 5:
                            raise ArithmeticError(("runtime scale", p, op, z))
                        if not gap and scale != p-1:
                            raise ArithmeticError(("fixed scale", p, op, z))
                        yield p, gap, op, a, b, coeff, scale


if __name__ == "__main__":
    for row in rows():
        print(*row)
