"""Regenerate checked rational powers with exact arithmetic and MPFR 4.2.

Run python3 -B tools/fixed_ratio.py > crates/numkit/tests/fixed_ratio.txt.
"""

import ctypes as c
import math
from fractions import Fraction

from fixed_roots import I32_MIN, I32_MAX, U32_MAX, project, rational
from half_turn import real
from transcendental import DOWN, UP, lib


def bound(coeff, s, a, b, side):
    """Directed 2048-bit power via a positive root of the magnitude."""
    negative = coeff < 0 and a % 2
    other = UP if side == DOWN else DOWN
    power_side = other if negative else side
    root_side = other if bool(negative) != (a < 0) else side
    with real() as t:
        if lib.mpfr_set_str(t, f"{abs(coeff)}E{-s}".encode(), 10, root_side):
            raise ValueError((coeff, s))
        lib.mpfr_rootn_ui(t, t, c.c_ulong(b), root_side)
        lib.mpfr_pow_si(t, t, c.c_long(a), power_side)
        if not lib.mpfr_number_p(t) or lib.mpfr_zero_p(t):
            raise ArithmeticError((coeff, s, a, b))
        buf = c.create_string_buffer(224)
        e = c.c_long()
        lib.mpfr_get_str(buf, c.byref(e), 10, 210, t, power_side)
        q = int(buf.value)
        return Fraction(-q if negative else q), e.value - 210, None


def vector(kind, coeff, s, numerator, denominator, *limits):
    g = math.gcd(numerator, denominator)
    a, b = numerator // g, denominator // g
    if not coeff or b <= 0 or (coeff < 0 and b % 2 == 0):
        raise ValueError((kind, coeff, s, numerator, denominator))
    root = rational(coeff, s, b)
    if root and (abs(root[0]) == 1 or abs(a) * len(str(abs(root[0].numerator))) <= 1500):
        # Preserve ceil(s*|a|/b), negated for negative powers.
        preferred = -((-s * abs(a)) // b)
        if a < 0:
            preferred = -preferred
        ends = [(root[0]**a, root[1]*a, preferred)]
    else:
        ends = [bound(coeff, s, a, b, side) for side in (DOWN, UP)]
    results = []
    for mode in range(10):
        answers = {project(*v, mode, *limits, kind == "dotnet") for v in ends}
        if len(answers) != 1:
            raise ArithmeticError((kind, coeff, s, a, b, mode, answers))
        results.append(answers.pop())
    print(kind, coeff, s, numerator, denominator, *results)


def cases(minimum, maximum, low, high):
    yield from [
        (-8, 0, 2, 6), (-8, 0, 4, 6), (-8, 0, -2, 6), (32, 0, -3, 5),
        (2, 0, 3, 2), (2, 0, -5, 2), (-3, 0, 2, 3), (-2, 0, -7, 9),
        (low, 0, 2, 3), (high, 0, 5, 4), (high, 0, -2, 1), (-3, 0, 0, U32_MAX),
        (-2, 0, I32_MAX, U32_MAX), (-2, 0, I32_MIN, U32_MAX),
        (-2, 0, I32_MIN, 2**31), (2, 0, I32_MIN, 1), (2, 0, I32_MAX, 1),
    ]
    if maximum == minimum:
        return
    yield from [
        (-80000, 4, 4, 6), (-80000, 4, -4, 6), (-1000, 3, 6, 9),
        (125, 3, -73, 1), (125, 0, -73, 1), (2, 0, -255, 1),
        (-1, minimum, I32_MIN, 1), (1, maximum, I32_MIN, 1),
        (10, minimum, I32_MAX, 1), (-1, maximum, I32_MAX, 1),
        (high, minimum, 3, 2), (low, maximum, -7, 3),
        (2, minimum, -5, 2), (2, maximum, 5, 2),
    ]
    s = min(maximum, len(str(high)) - 1)
    yield 10**s - 1, s, I32_MAX, 1
    yield 10**s + 1, s, I32_MIN, 1
    yield -(10**s + 1), s, I32_MAX, U32_MAX


if __name__ == "__main__":
    if lib.mpfr_set_emin(c.c_long(-10**11)) or lib.mpfr_set_emax(c.c_long(10**11)):
        raise ArithmeticError("MPFR must support wide exponents")
    for name, minimum, maximum, low, high in [
        *[(f"fixed{b}", 0, 0, -2**(b-1), 2**(b-1)-1) for b in [32, 64, 96, 128, 256]],
        ("numeric", 0, 0, 1-10**76, 10**76-1),
        ("compact", -128, 127, -2**55, 2**55-1),
        ("dotnet", 0, 28, 1-2**96, 2**96-1),
        *[(f"scaled{b}", I32_MIN, I32_MAX, -2**(b-1), 2**(b-1)-1) for b in [96, 128, 256]],
    ]:
        for row in cases(minimum, maximum, low, high):
            vector(name, *row, minimum, maximum, low, high)
