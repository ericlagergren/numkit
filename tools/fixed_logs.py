"""Regenerate exact and directed MPFR vectors for shifted logarithms.

Run python3 -B tools/fixed_logs.py > crates/numkit/tests/fixed_logs.txt.
"""

import ctypes as c
import decimal as d
from fractions import Fraction

from half_turn import real
from transcendental import DOWN, UP, lib, modes


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1


def endpoint(x, base, side):
    """Both logarithms increase on x > -1."""
    with real() as z:
        if lib.mpfr_set_str(z, str(x).encode(), 10, side):
            raise ValueError(x)
        getattr(lib, f"mpfr_log{base}p1")(z, z, side)
        if not lib.mpfr_number_p(z):
            raise ArithmeticError((x, base))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(x, base):
    """Check integer logarithms by repeated exact division."""
    if not x:
        return [x], -x.as_tuple().exponent
    y = 1 + Fraction(x)
    if y <= 0:
        raise ValueError(x)
    sign = -1 if y < 1 else 1
    if y < 1:
        y = 1 / y
    if y.denominator == 1:
        m = y.numerator
        n = 0
        while m % base == 0:
            m //= base
            n += 1
        if m == 1:
            return [d.Decimal(sign*n)], 0
    return [endpoint(x, base, side) for side in (DOWN, UP)], None


def project(y, preferred, mode, name, minimum, maximum, limit):
    """Try each eligible decimal quantum from finest to coarsest."""
    if y.is_signed() and name not in ("dotnet", "numeric"):
        limit += 1
    digits = len(str(limit))
    scale = min(maximum, digits - 1 - y.adjusted())
    if preferred is not None:
        scale = min(scale, preferred)
    scale = max(minimum, scale)
    if y.adjusted() + scale >= digits:
        return "range"
    if isinstance(mode, tuple):
        mode = mode[y.is_signed()]
    while scale >= minimum:
        q = y.scaleb(scale).to_integral_value(rounding=mode)
        if q.copy_abs() <= limit:
            coeff = "-0" if name == "dotnet" and q.is_zero() and q.is_signed() else str(int(q))
            return f"{coeff}:{scale}"
        scale -= 1
    return "range"


def vector(name, coeff, scale, *limits):
    x = d.Decimal(f"{coeff}E{-scale}")
    results = []
    for base in (2, 10):
        ends, preferred = bounds(x, base)
        for mode in modes:
            values = {project(y, preferred, mode, name, *limits) for y in ends}
            if len(values) != 1:
                raise ArithmeticError((name, x, base, mode, values))
            results.append(values.pop())
    print(name, coeff, scale, *results)


def cases(minimum, maximum, limit):
    d = len(str(limit)) - 1
    for n in (0, 1, 2, 3, 7, 8, 9, 99, 10**d-1, 10**d, limit-1, limit):
        yield n, 0
    if minimum == maximum:
        return
    yield 0, 2
    yield -5, 1
    yield -75, 2
    yield 300, 2
    s = min(d, maximum)
    for m in (1, 2, 5**s-1, 5**s, 5**s+1):
        yield m - 10**s, s
    for sign in [1, -1]:
        yield sign*9999, 6
        yield sign, 2
        yield sign*10001, 6
        yield sign, min(300, maximum)
        if maximum >= d+2:
            yield sign*limit, d+2
    for a in (89, 90, 91, 127, 278, 279, 280, 281):
        if -a >= minimum:
            yield 1, -a
            yield limit, d-a


if __name__ == "__main__":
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
