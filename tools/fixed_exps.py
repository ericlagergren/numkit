"""Regenerate exact and directed references for checked powers of two and ten.

Run python3 -B tools/fixed_exps.py > crates/numkit/tests/fixed_exps.txt.
"""

import ctypes as c
import decimal as d
import math

from half_turn import real
from transcendental import DOWN, UP, lib, modes


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1


def endpoint(x, base, side):
    """Both exponentials increase on the full real line."""
    with real() as z:
        if lib.mpfr_set_str(z, str(x).encode(), 10, side):
            raise ValueError(x)
        getattr(lib, f"mpfr_exp{base}")(z, z, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((x, base))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(x, base):
    """Use short exact coefficients on representable results and ties."""
    if x == x.to_integral_value():
        n = int(x)
        if base == 10:
            return [d.Decimal(f"1E{n}")], -n
        if abs(n) <= 512:
            y = d.Decimal(2**n) if n >= 0 else d.Decimal(f"{5**(-n)}E{n}")
            return [y], max(0, -n)
    return [endpoint(x, base, side) for side in (DOWN, UP)], None


def project(y, preferred, mode, minimum, maximum, limit):
    """Try each eligible decimal quantum from finest to coarsest."""
    digits = len(str(limit))
    scale = min(maximum, digits - 1 - y.adjusted())
    if preferred is not None:
        scale = min(scale, preferred)
    scale = max(minimum, scale)
    if y.adjusted() + scale >= digits:
        return "range"
    if isinstance(mode, tuple):
        mode = mode[0]  # Always round a positive output.
    while scale >= minimum:
        q = y.scaleb(scale).to_integral_value(rounding=mode)
        if q <= limit:
            return f"{int(q)}:{scale}"
        scale -= 1
    return "range"


def vector(name, coeff, scale, *limits):
    x = d.Decimal(f"{coeff}E{-scale}")
    results = []
    for base in (2, 10):
        ends, preferred = bounds(x, base)
        for mode in modes:
            values = {project(y, preferred, mode, *limits) for y in ends}
            if len(values) != 1:
                raise ArithmeticError((name, x, base, mode, values))
            results.append(values.pop())
    print(name, coeff, scale, *results)


def cases(minimum, maximum, limit):
    for n in (0, 1, -1, 2, -2, 18, 38, 76, -77, 127, -218, -219, 508,
              509, -512, 513, I32_MAX, I32_MIN):
        yield n, 0
    if limit >= 10**11:
        for sign in [1, -1]:
            for n in (10**11-1, 10**11, 10**11+1):
                yield sign*n, 0
    if maximum == minimum:
        return
    yield 100, 2
    s = min(len(str(limit)) - 1, maximum)
    for sign in [1, -1]:
        yield sign, 1
        yield sign*125, 3
        yield sign*(10**s-1), s
        yield sign*(10**s+1), s
        yield sign, min(maximum, 300)
        if maximum >= 91:
            yield sign, 90
            yield sign, 91
        if maximum == I32_MAX:
            yield sign*limit, 90+s
            yield sign*limit, 91+s
            # Sample the binary threshold on either side of the scale limit.
            k = int(I32_MAX / math.log10(2))
            for offset in (-1, 0, 1, 2):
                yield sign*(k+offset), 0


if __name__ == "__main__":
    if lib.mpfr_set_emin(c.c_long(-10**12)) or lib.mpfr_set_emax(c.c_long(10**12)):
        raise ArithmeticError("MPFR must support wide exponents")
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
