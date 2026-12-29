"""Public binary::Context arithmetic fixtures, gmpy2 2.3.2 / MPFR 4.2.2.

python3 tools/binary_mpfr.py > crates/numkit/tests/binary_mpfr.txt
"""

from fractions import Fraction as Q

import gmpy2 as g

MODES = (g.RoundToNearest, g.RoundDown, g.RoundUp, g.RoundToZero, g.RoundAwayZero)


def cases(p, emin, emax):
    unit = Q(2) ** (1 - p)
    normal = Q(2) ** emin
    tiny = normal * unit
    top = (2 - unit) * (1 << emax)
    for sign in (1, -1):
        yield "plus", sign * (1 + unit / 2)
        yield "plus", sign * (1 + 3 * unit / 2)
        yield "add", sign * (1 + unit / 2), sign * tiny
        yield "sub", sign, sign * tiny
        yield "mul", sign * top, 2
        yield "add", sign * top, (unit / 2) * (1 << emax)
        yield "div", sign, 3
        yield "div", sign * tiny, 2
        yield "div", sign * normal, 2
        yield "mul", sign * normal, 1 - unit / 2
        yield "mul", sign * normal, 1 - unit / 4
        yield "fma", sign * tiny, Q(1, 2), sign * normal
        yield "fma", sign * top, 2, -sign * top
        yield "fma", sign * (1 + unit), 1 - unit, -sign
        yield "fmod", sign * (7 + unit / 2), 2
    yield "sub", 1, 1
    yield "sqrt", 2
    yield "sqrt", Q(1, 4)
    yield "sqrt", -1
    yield "hypot", 3, 4
    yield "hypot", 1, tiny
    yield "hypot", tiny, tiny
    yield "div", 1, 0
    yield "div", 0, 0


def is_tiny(op, args, emin):
    # Numkit tests the exact magnitude before rounding. For roots
    # compare squares instead of approximating an irrational result.
    x, y, z = (*args, 0, 0)[:3]
    normal = Q(2) ** emin
    if op == "sqrt":
        return 0 < x < normal**2
    if op == "hypot":
        return 0 < x*x + y*y < normal**2
    if op == "div" and y == 0:
        return False
    value = {
        "plus": lambda: x,
        "add": lambda: x + y,
        "sub": lambda: x - y,
        "mul": lambda: x * y,
        "div": lambda: x / y,
        "fma": lambda: x * y + z,
        "fmod": lambda: x - int(x / y) * y,
    }[op]()
    return 0 < abs(value) < normal


def exact(x):
    # All denominators are powers of two. Convert before narrowing the
    # exponent range, keeping every bit even for over-precision inputs.
    result = g.mpfr(g.mpq(x.numerator, x.denominator), max(2, x.numerator.bit_length()))
    if result != g.mpq(x.numerator, x.denominator):
        raise ArithmeticError("inexact input")
    return result


def text(x):
    if x.is_nan():
        return "NaN"
    sign = "-" if x.is_signed() else ""
    if x.is_infinite():
        return sign + "Infinity"
    if x == 0:
        return sign + "0"
    n, exp = x.as_mantissa_exp()
    shift = g.bit_scan1(abs(n))
    return f"{sign}0x{abs(n) >> shift:x}p{exp + shift}"


def reference(p, emin, emax, mode, op, args):
    # MPFR uses [1/2,1) significands and subnormalizes from the
    # minimum nonzero exponent rather than the minimum normal exponent.
    with g.context(precision=p, emin=emin-p+2, emax=emax+1,
                   round=mode, subnormalize=True) as cx:
        cx.clear_flags()
        value = getattr(cx, op)(*args)
        flags = "".join(c for c, flag in (
            ("i", cx.inexact), ("o", cx.overflow), ("u", cx.underflow),
            ("v", cx.invalid), ("z", cx.divzero)) if flag)
    return f"{text(value)}:{flags or '-'}"


if __name__ == "__main__":
    for p, emin, emax in [(3, -4, 4), (24, -126, 127), (53, -1022, 1023),
                          (113, -16382, 16383), (257, -1024, 1024)]:
        for op, *values in cases(p, emin, emax):
            fractions = list(map(Q, values))
            tiny = is_tiny(op, fractions, emin)
            args = list(map(exact, fractions))
            results = [reference(p, emin, emax, m, op, args) for m in MODES]
            print(p, emin, emax, op, int(tiny), *map(text, args), *results)
