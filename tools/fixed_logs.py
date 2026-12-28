"""Regenerate exact and directed MPFR vectors for logarithms and inverse hyperbolics.

Run python3 -B tools/fixed_logs.py > crates/numkit/tests/fixed_logs.txt
Use --standard for fixed_standard_logs.txt and --inverse for fixed_inverse_hyperbolics.txt.
"""

import argparse
import ctypes as c
import decimal as d
from fractions import Fraction

from half_turn import real
from transcendental import DOWN, UP, lib, modes


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1


def endpoint(x, op, side):
    """Each function increases throughout its domain."""
    with real() as z:
        if lib.mpfr_set_str(z, str(x).encode(), 10, side):
            raise ValueError(x)
        getattr(lib, f"mpfr_{op}")(z, z, side)
        if not lib.mpfr_number_p(z):
            raise ArithmeticError((x, op))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(x, op):
    """Check integer logarithms by repeated exact division."""
    if op in ("asinh", "acosh", "atanh"):
        if not x:
            return [x], -x.as_tuple().exponent
        if op == "acosh" and x == 1:
            return [d.Decimal(0)], 0
        return [endpoint(x, op, side) for side in (DOWN, UP)], None
    shifted = op in ("log1p", "log2p1", "log10p1")
    if shifted and not x:
        return [x], -x.as_tuple().exponent
    y = int(shifted) + Fraction(x)
    if y <= 0:
        raise ValueError(x)
    if y == 1:
        return [d.Decimal(0)], 0
    base = {"log2p1": 2, "log2": 2, "log10p1": 10, "log10": 10}.get(op)
    sign = -1 if y < 1 else 1
    if y < 1:
        y = 1 / y
    if base and y.denominator == 1:
        m = y.numerator
        n = 0
        while m % base == 0:
            m //= base
            n += 1
        if m == 1:
            return [d.Decimal(sign*n)], 0
    return [endpoint(x, op, side) for side in (DOWN, UP)], None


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


def vector(ops, name, coeff, scale, *limits):
    x = d.Decimal(f"{coeff}E{-scale}")
    results = []
    for op in ops:
        if op in ("log", "log2", "log10") and x <= 0:
            results.extend(["negative" if x else "zero"] * len(modes))
            continue
        if (op == "atanh" and x.copy_abs() > 1) or (op == "acosh" and x < 1):
            results.extend(["domain"] * len(modes))
            continue
        if op == "atanh" and x.copy_abs() == 1:
            results.extend(["pole"] * len(modes))
            continue
        ends, preferred = bounds(x, op)
        for mode in modes:
            values = {project(y, preferred, mode, name, *limits) for y in ends}
            if len(values) != 1:
                raise ArithmeticError((name, x, op, mode, values))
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


def standard_cases(minimum, maximum, limit):
    # Include exact decimal and binary powers and both neighbors.
    digits = len(str(limit)) - 1
    for m in [0, 1, 2, 3, 7, 8, 9, 10**digits, 1 << (limit.bit_length()-1), limit]:
        yield m, 0
    if minimum == maximum:
        return
    s = min(maximum, digits)
    for m in [0, 1, 10**s-1, 10**s, 10**s+1, 1-10**s]:
        yield m, s
    for k in (1, 12, 77, 78, 100, 109):
        if k <= maximum and 5**k <= limit:
            for delta in (-1, 0, 1):
                yield 5**k + delta, k
    if maximum > 110 and limit >= 5**109:
        yield 5**109, 110
        yield 5**109, 111
    for k in (83, 84, 85, 300):
        if k <= maximum:
            for sign in (-1, 1):
                yield sign, k
                if k + digits <= maximum:
                    yield sign * limit, k + digits
    if minimum <= -100:
        yield 1, -100
        yield limit, -100


def inverse_cases(minimum, maximum, limit):
    for m in (0, 1, -1, 2, -2, 5, 10, -10, limit, -limit):
        yield m, 0
    if minimum == maximum:
        return
    yield 0, 2
    digits = len(str(limit)) - 1
    s = min(digits, maximum)
    for sign in (-1, 1):
        for m in (1, 5, 9, 19):
            yield sign*m, 1
        for delta in (-1, 0, 1):
            yield sign * (10**s + delta), s
        for k in (42, 43, 44, 120):
            if k <= maximum:
                yield sign, k
            if k + digits <= maximum:
                yield sign * limit, k + digits
        for a in (149, 150, 151, 152, 250):
            if -a >= minimum:
                yield sign, -a
            if digits-a >= minimum:
                yield sign*limit, digits-a


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--standard", action="store_true")
    group.add_argument("--inverse", action="store_true")
    args = parser.parse_args()
    if args.inverse:
        rows, ops = inverse_cases, ("asinh", "acosh", "atanh")
    elif args.standard:
        rows, ops = standard_cases, ("log", "log2", "log10", "log1p")
    else:
        rows, ops = cases, ("log2p1", "log10p1")
    with d.localcontext(prec=600, Emax=10**12, Emin=-10**12):
        for name, minimum, maximum, limit in [
            *[(f"fixed{b}", 0, 0, 2**(b-1)-1) for b in [32, 64, 96, 128, 256]],
            ("numeric", 0, 0, 10**76-1),
            ("compact", -128, 127, 2**55-1),
            ("dotnet", 0, 28, 2**96-1),
            *[(f"scaled{b}", I32_MIN, I32_MAX, 2**(b-1)-1) for b in [96, 128, 256]],
        ]:
            for row in rows(minimum, maximum, limit):
                vector(ops, name, *row, minimum, maximum, limit)
