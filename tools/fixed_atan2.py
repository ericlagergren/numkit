"""Directed two-argument angle projections with MPFR 4.2 and libmpdec.

Run python3 -B tools/fixed_atan2.py > crates/numkit/tests/fixed_atan2.txt.
"""

import ctypes as c
import decimal as d

from fixed_turns import I32_MIN, I32_MAX, project, verify_pi
from half_turn import real
from transcendental import DOWN, UP, lib, modes


def endpoint(op, y, x, side):
    """On one quadrant the derivative signs are sign(x) and -sign(y)."""
    other = UP if side == DOWN else DOWN
    with real() as z, real() as u, real() as v:
        if lib.mpfr_set_str(u, str(y).encode(), 10, other if x < 0 else side):
            raise ValueError(y)
        if lib.mpfr_set_str(v, str(x).encode(), 10, other if y > 0 else side):
            raise ValueError(x)
        getattr(lib, "mpfr_" + op)(z, u, v, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((op, x, y))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(op, y, x):
    if not y and x >= 0:
        return [d.Decimal(0)], 0
    if op == "atan2pi":
        sign = -1 if y < 0 else 1
        if not y:
            return [d.Decimal(1)], 0
        if not x:
            return [d.Decimal(sign) / 2], 1
        if abs(x) == abs(y):
            return [d.Decimal(sign * (1 if x > 0 else 3)) / 4], 2
    return [endpoint(op, y, x, side) for side in (DOWN, UP)], None


def vector(name, my, sy, mx, sx, *limits):
    y = d.Decimal(f"{my}E{-sy}")
    x = d.Decimal(f"{mx}E{-sx}")
    results = []
    for op in ("atan2", "atan2pi"):
        values, preferred = bounds(op, y, x)
        for mode in modes:
            projected = {project(z, preferred, mode, name, *limits) for z in values}
            if len(projected) != 1:
                raise ArithmeticError((op, name, y, x, mode, projected))
            results.append(projected.pop())
    print(name, my, sy, mx, sx, *results)


def cases(minimum, maximum, limit):
    for y, x in [(0, 0), (0, -1), (0, 1), (1, 0), (-1, 0)]:
        yield y, 0, x, 0
    for sy in (-1, 1):
        for sx in (-1, 1):
            for a, b in ((1, 1), (3, 4), (limit, 1), (1, limit), (limit, limit-1)):
                yield sy*a, 0, sx*b, 0
            if minimum == maximum:
                continue
            yield sy*10, 1, sx, 0
            yield sy*39, 1, sx*475, 2
            for gap in (42, 43, 83, 84, 120):
                if gap <= maximum:
                    yield sy*2, gap, sx*3, 0
                    yield sy*2, 0, sx*3, gap
    if maximum == I32_MAX:
        for k in (43, 72, 84, 120):
            yield 1, k, 1, 0
            yield -1, k, 2, 0
            yield -8, k, 3, 0
    if limit == 2**255 - 1 and maximum == I32_MAX:
        # A nonzero excess of less than 10^-152 above a scaled midpoint.
        for k in (75, 76, 77, 83, 84, 99):
            for sign in (-1, 1):
                yield sign*(25*10**75 + 2), k, 10**76 + 1, 0


if __name__ == "__main__":
    verify_pi()
    with d.localcontext(prec=600, Emax=10**12, Emin=-10**12):
        for name, minimum, maximum, limit in [
            *[(f"fixed{b}", 0, 0, 2**(b-1)-1) for b in [32, 64, 96, 128, 256]],
            ("numeric", 0, 0, 10**76-1),
            ("compact", -128, 127, 2**55-1),
            ("dotnet", 0, 28, 2**96-1),
            *[(f"scaled{b}", I32_MIN, I32_MAX, 2**(b-1)-1) for b in [96, 128, 256]],
        ]:
            for row in cases(minimum, maximum, limit):
                vector(name, *row, minimum, maximum, limit)
