"""Directed MPFR 4.2 and libmpdec references for fixed logaddexp.

Run python3 -B tools/fixed_logaddexp.py > crates/numkit/tests/fixed_logaddexp.txt.
"""

import ctypes as c
import decimal as d

from flint import arb, ctx

from fixed_turns import I32_MIN, I32_MAX, project
from transcendental import DOWN, UP, lib, modes
from word_logaddexp import endpoint


def vector(name, mx, sx, my, sy, *limits):
    a, b = sorted((d.Decimal(f"{mx}E{-sx}"), d.Decimal(f"{my}E{-sy}")), reverse=True)
    values = [endpoint(a, b, side) for side in (DOWN, UP)]
    # Check the complete Arb ball lies strictly inside the MPFR bracket.
    u, v = arb(str(a)), arb(str(b))
    result = u + (v-u).exp().log1p()
    if not arb(str(values[0])) < result < arb(str(values[1])):
        raise ArithmeticError((name, a, b))
    results = []
    for mode in modes:
        projected = {project(z, None, mode, name, *limits) for z in values}
        if len(projected) != 1:
            raise ArithmeticError((name, a, b, mode, projected))
        results.append(projected.pop())
    print(name, mx, sx, my, sy, *results)


def cases(minimum, maximum, limit):
    for a, b in [(0, 0), (-1, -1), (-1, -2), (1, -1), (42, -100),
                 (limit, limit), (-limit, 1-limit), (-limit, -limit)]:
        yield a, 0, b, 0
    if minimum == maximum:
        return
    for scale in (1, maximum):
        yield limit, scale, limit, scale
        yield -limit, scale, -limit, scale
    yield 42, 2, -37, 1
    yield 3, 0, 3, maximum
    # Both signs close to log(exp(x) + exp(x)) = 0.
    s = min(60, maximum, len(str(limit))-1)
    q = int(d.Decimal(2).ln().scaleb(s))
    for j in (q, q + 1):
        yield -j, s, -j, s
    if minimum == -128:
        yield limit, minimum, limit, minimum
        yield -limit, minimum, -limit, minimum
    if maximum == I32_MAX:
        # Place the correction on both sides of the finest quantum.
        gap = int(I32_MAX * d.Decimal(10).ln())
        for k in (gap-1, gap, gap+1, gap+2):
            yield 0, 0, -k, 0
            yield -1, I32_MAX, -k, 0
        for k in (4_000_001, 9_999_999_999, 10_000_000_000):
            yield 0, 0, -k, 0


if __name__ == "__main__":
    ctx.prec = 2600
    # Cover exp(-10^10) and the smallest i32 decimal quantum on LP64.
    lib.mpfr_get_emin.restype = c.c_long
    emin = lib.mpfr_get_emin()
    if lib.mpfr_set_emin(c.c_long(-(1 << 40))):
        raise ArithmeticError("MPFR exponent range")
    try:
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
    finally:
        lib.mpfr_set_emin(c.c_long(emin))
