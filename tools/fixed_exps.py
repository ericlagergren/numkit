"""Regenerate exact and directed references for exponentials and hyperbolic functions.

Run python3 -B tools/fixed_exps.py with --shifted for binary/decimal
increments, --natural for exp and exp_m1, or --hyperbolic for sinh, cosh and tanh.
"""

import ctypes as c
import decimal as d
import math
import sys

from half_turn import real
from transcendental import DOWN, UP, lib, modes


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1


def endpoint(x, op, side):
    """Every function here increases on the supplied domain."""
    with real() as z:
        if lib.mpfr_set_str(z, str(x).encode(), 10, side):
            raise ValueError(x)
        getattr(lib, f"mpfr_{op}")(z, z, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((x, op))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(x, base, shifted):
    """Use short exact coefficients on representable results and ties."""
    if base in ("sinh", "cosh", "tanh"):
        if not x:
            if base == "cosh":
                return [d.Decimal(1)], 0
            return [x], -x.as_tuple().exponent
        if base == "cosh":
            x = x.copy_abs()
        elif base == "tanh" and x.copy_abs() >= 512:
            # 0 < 1 - |tanh(x)| < 2 exp(-1024). Move one unit
            # toward zero at 100 places, below every fitting grid.
            return [d.Decimal("0." + "9"*100).copy_sign(x)], None
        return [endpoint(x, base, side) for side in (DOWN, UP)], None
    if not x and not shifted:
        return [d.Decimal(1)], 0
    if x == x.to_integral_value():
        n = int(x)
        if shifted and n == 0:
            return [x], -x.as_tuple().exponent
        if shifted and n < -512:
            # 0 < b^n < 10^-154. A positive displacement of 10^-100
            # from -1 lies in the same open rounding cell on every grid.
            return [d.Decimal("-0." + "9"*100)], None
        if shifted and base == 10:
            # Retain at least 100 nines before truncating. No destination
            # can inspect more than 78 digits and a nonzero suffix.
            k = min(abs(n), 100)
            e = n-k if n > 0 else -k
            sign = "-" if n < 0 else ""
            return [d.Decimal(f"{sign}{'9'*k}E{e}")], max(0, -n)
        if base == 10:
            return [d.Decimal(f"1E{n}")], -n
        if base == 2 and abs(n) <= 512:
            y = d.Decimal(2**n) if n >= 0 else d.Decimal(f"{5**(-n)}E{n}")
            return [y-1 if shifted else y], max(0, -n)
    suffix = "m1" if shifted else ""
    return [endpoint(x, f"exp{base}{suffix}", side) for side in (DOWN, UP)], None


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


def vector(operations, name, coeff, scale, *limits):
    x = d.Decimal(f"{coeff}E{-scale}")
    results = []
    for base, shifted in operations:
        ends, preferred = bounds(x, base, shifted)
        for mode in modes:
            values = {project(y, preferred, mode, name, *limits) for y in ends}
            if len(values) != 1:
                raise ArithmeticError((name, x, base, mode, values))
            results.append(values.pop())
    print(name, coeff, scale, *results)


def cases(shifted, minimum, maximum, limit):
    for n in (0, 1, -1, 2, -2, 18, 38, 76, -77, 127, -218, -219, 508,
              509, -512, 513, I32_MAX, I32_MIN):
        yield n, 0
    if limit >= 10**11:
        for sign in [1, -1]:
            for n in (10**11-1, 10**11, 10**11+1):
                yield sign*n, 0
    if maximum == minimum:
        return
    if shifted:
        yield 0, 2
        for m, s in [(9999, 6), (1, 2), (10001, 6), (775, 1), (2535, 1)]:
            yield m, s
            yield -m, s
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


def natural_cases(minimum, maximum, limit):
    # Sample the transition at exp(x) ~= 10^(-i32::MAX), and
    # exp(x) ~= max coefficient * 10^(-i32::MIN) for each width.
    if maximum == I32_MAX:
        lo = -int(maximum * math.log(10))
        hi = int(math.log(limit) - minimum * math.log(10))
        for offset in (-2, -1, 0, 1, 2):
            yield lo+offset, 0
            yield hi+offset, 0
    digits = len(str(limit)) - 1
    for sign in (-1, 1):
        for k in (83, 84, 85):
            if maximum >= k:
                yield sign, k
            if maximum >= k + digits:
                yield sign * limit, k + digits
        # Resolve both sides of exp(±ln 2) and exp(ln(3/2))−1.
        s = min(maximum, digits)
        if s:
            for ratio in (d.Decimal(2), d.Decimal("1.5")):
                m = int(ratio.ln().scaleb(s))
                yield sign * m, s
                yield sign * (m+1), s


def hyperbolic_cases(minimum, maximum, limit):
    yield 0, 0
    for sign in (-1, 1):
        for m in (1, 2, 18, 47, 99, 100, 101, 336, 337, 511, 512, I32_MAX):
            yield sign * m, 0
        if limit >= 10**11:
            for m in (10**11-1, 10**11):
                yield sign * m, 0
    if minimum == maximum:
        return
    yield 0, 2
    digits = len(str(limit)) - 1
    for sign in (-1, 1):
        for k in (1, 42, 43, 44, 120):
            if maximum >= k:
                yield sign, k
            if maximum >= k + digits:
                yield sign * limit, k + digits
        # All three transition points can have non-terminating
        # logarithms or exact decimal arguments in the input.
        for value in (d.Decimal(10).ln(), d.Decimal(100), 146*d.Decimal(10).ln()):
            s = min(maximum, digits - value.adjusted() - 1)
            m = int(value.scaleb(s))
            for offset in (0, 1):
                yield sign * (m + offset), s
        yield sign * 99999, 3
        if maximum == I32_MAX:
            # The largest finite value is near exp(|x|)/2.
            k = int(math.log(2*limit) - minimum * math.log(10))
            for offset in (-1, 0, 1, 2):
                yield sign * (k+offset), 0


if __name__ == "__main__":
    if lib.mpfr_set_emin(c.c_long(-10**12)) or lib.mpfr_set_emax(c.c_long(10**12)):
        raise ArithmeticError("MPFR must support wide exponents")
    hyperbolic = "--hyperbolic" in sys.argv
    natural = "--natural" in sys.argv
    shifted = "--shifted" in sys.argv or natural
    # The MPFR names for the natural base have no base suffix.
    operations = (("", False), ("", True)) if natural else ((2, shifted), (10, shifted))
    if hyperbolic:
        operations = (("sinh", False), ("cosh", False), ("tanh", False))
    with d.localcontext(prec=600, Emax=10**12, Emin=-10**12):
        for name, minimum, maximum, limit in [
            *[(f"fixed{b}", 0, 0, 2**(b-1)-1) for b in [32, 64, 96, 128, 256]],
            ("numeric", 0, 0, 10**76-1),
            ("compact", -128, 127, 2**55-1),
            ("dotnet", 0, 28, 2**96-1),
            *[(f"scaled{b}", I32_MIN, I32_MAX, 2**(b-1)-1) for b in [96, 128, 256]],
        ]:
            if hyperbolic:
                for row in hyperbolic_cases(minimum, maximum, limit):
                    vector(operations, name, *row, minimum, maximum, limit)
                continue
            for row in cases(shifted, minimum, maximum, limit):
                vector(operations, name, *row, minimum, maximum, limit)
            if natural:
                for row in natural_cases(minimum, maximum, limit):
                    vector(operations, name, *row, minimum, maximum, limit)
