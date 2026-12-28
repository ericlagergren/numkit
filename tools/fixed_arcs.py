"""Generate inverse angle projections with MPFR 4.2 and libmpdec.

Run python3 -B tools/fixed_arcs.py > crates/numkit/tests/fixed_arcs.txt.
"""

import ctypes as c
import decimal as d

from fixed_turns import I32_MIN, I32_MAX, project, verify_pi
from half_turn import real
from transcendental import DOWN, UP, lib, modes


def endpoint(op, x, side):
    with real() as z:
        other = UP if side == DOWN else DOWN
        direction = other if op.startswith("acos") else side
        if lib.mpfr_set_str(z, str(x).encode(), 10, direction):
            raise ValueError(x)
        getattr(lib, "mpfr_" + op)(z, z, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((op, x))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(op, x):
    if abs(x) > 1 and not op.startswith("atan"):
        return [], None
    if not x:
        if not op.startswith("acos"):
            return [x], -x.as_tuple().exponent
        if op == "acospi":
            return [d.Decimal("0.5")], 1
    if abs(x) == 1:
        if op.startswith("acos") and x > 0:
            return [d.Decimal(0)], 0
        if op == "acospi":
            return [d.Decimal(1)], 0
        if op == "asinpi":
            return [x / 2], 1
        if op == "atanpi":
            return [x / 4], 2
    return [endpoint(op, x, side) for side in (DOWN, UP)], None


def vector(name, coeff, scale, *limits):
    x = d.Decimal(f"{coeff}E{-scale}")
    results = []
    for op in ("asin", "acos", "atan", "asinpi", "acospi", "atanpi"):
        values, preferred = bounds(op, x)
        for mode in modes:
            projected = {project(y, preferred, mode, name, *limits) for y in values}
            if len(projected) > 1:
                raise ArithmeticError((op, name, x, mode, projected))
            results.append(projected.pop() if projected else "domain")
    print(name, coeff, scale, *results)


def cases(minimum, maximum, limit):
    for m in (0, 1, -1, 2, -2, limit, -limit):
        yield m, 0
    if minimum == maximum:
        return
    yield 0, 2
    s = min(len(str(limit))-1, maximum)
    for sign in (-1, 1):
        for m in (1, 5, 7, 8, 10):
            yield sign*m, 1
        for delta in (-1, 1):
            yield sign*(10**s+delta), s
        for k in (42, 43, 83, 84, 120):
            if k <= maximum:
                yield sign, k
            if -k >= minimum:
                yield sign, -k
        if maximum == I32_MAX:
            yield sign, -151
            yield sign*limit, s+43
            yield sign*limit, s+120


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
