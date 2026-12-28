"""Regenerate scale-aware fixed roots using 1024-bit directed MPFR endpoints.

Run python3 -B tools/fixed_roots.py > crates/numkit/tests/fixed_roots.txt.
"""

import ctypes as c
from decimal import Decimal
from fractions import Fraction

from decimal_roots import DOWN, UP, endpoint, lib


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1
U32_MAX = 2**32 - 1


def rational(m, s, degree):
    """If rational, return (fraction, exponent, preferred scale)."""
    n = abs(degree)
    preferred = -((-s) // n)
    while m % 10 == 0:
        m //= 10
        s -= 1
    if s % n:
        return None
    if abs(m) == 1:
        root = 1
    elif n >= abs(m).bit_length():
        return None
    else:
        low = 1
        high = abs(m) + 1
        while high > low + 1:
            mid = (low + high) // 2
            if mid**n > abs(m):
                high = mid
            else:
                low = mid
        if low**n != abs(m):
            return None
        root = low
    if m < 0:
        root = -root
    if degree < 0:
        return Fraction(1, root), s // n, -preferred
    return Fraction(root), -(s // n), preferred


def rounded(value, mode):
    """Return the rounded magnitude, allowing for sign-dependent modes."""
    numerator, denominator = abs(value).as_integer_ratio()
    q, r = divmod(numerator, denominator)
    mid = 2*r - denominator
    neg = value < 0
    up = [
        mid > 0 or (mid == 0 and q % 2), mid >= 0, mid > 0,
        mid > 0 or (mid == 0 and not neg), mid > 0 or (mid == 0 and neg),
        False, True, neg, not neg, q % 10 in (0, 5),
    ]
    return q + int(r != 0 and up[mode])


def project(value, e, preferred, mode, minimum, maximum, low, high, signed_zero):
    """Round an exact fractional multiple of 10^e once at each candidate scale."""
    digits = len(str(high))
    order = len(str(abs(value.numerator))) - len(str(value.denominator))
    if abs(value) < Fraction(10)**order:
        order -= 1
    order += e
    scale = max(minimum, min(maximum, digits - 1 - order))
    if preferred is not None:
        den = value.denominator
        places = 0
        while den % 2 == 0 or den % 5 == 0:
            den //= 10 if den % 10 == 0 else (2 if den % 2 == 0 else 5)
            places += 1
        if den == 1:
            scale = max(minimum, min(scale, max(preferred, places - e)))
    while scale >= minimum:
        if order + scale >= digits:
            return "range"
        if order + scale < -1:
            arg = Fraction(-1 if value < 0 else 1, 10)
        else:
            arg = value * Fraction(10)**(e + scale)
        q = rounded(arg, mode)
        if q <= (-low if value < 0 else high):
            sign = "-" if value < 0 and (q or signed_zero) else ""
            return f"{sign}{q}:{scale}"
        scale -= 1
    return "range"


def vector(kind, m, s, degree, *limits):
    cert = rational(m, s, degree)
    if cert is None:
        ends = []
        for direction in [DOWN, UP]:
            y = endpoint(Decimal(f"{m}E{-s}"), degree, direction)
            ex = y.as_tuple().exponent
            z = int("".join(map(str, y.as_tuple().digits)))
            ends.append((Fraction(-z if y.is_signed() else z), ex, None))
    else:
        ends = [cert]
    outputs = []
    for mode in range(10):
        values = {project(*v, mode, *limits, kind == "dotnet") for v in ends}
        if len(values) != 1:
            raise ArithmeticError((kind, m, s, degree, mode, values))
        outputs.append(values.pop())
    print(kind, m, s, degree, *outputs)


def cases(minimum, maximum, low, high):
    yield from [
        (2, 0, 1), (2, 0, 2), (2, 0, 3), (2, 0, U32_MAX),
        (-2, 0, U32_MAX), (-8, 0, 3), (32, 0, 5), (81, 0, 4),
        (low, 0, 3), (high, 0, 7), (high - 1, 0, 63),
    ]
    if (-low).bit_count() == 1:
        # The signed minimum is the negative of an exact odd power of two.
        yield low, 0, (-low).bit_length() - 1
    if maximum == minimum:
        return
    yield from [
        (1, minimum, 1), (-1, minimum, 1), (high, maximum, 1),
        (100, 2, 3), (1000, 6, 3), (-27000, 3, 3), (625, 4, 4),
        (low, minimum, 5), (low, maximum, 3), (high, minimum, 3),
        (high - 1, maximum, 17), (1, minimum, U32_MAX),
        (-1, maximum, U32_MAX), (2, maximum, 3),
    ]
    s = min(maximum, len(str(high)) - 1)
    yield 10**s - 1, s, U32_MAX
    yield 10**s + 1, s, U32_MAX


if __name__ == "__main__":
    # Decimal exponents at the i32 limits exceed MPFR's default binary range.
    if lib.mpfr_set_emin(c.c_long(-10**10)) or lib.mpfr_set_emax(c.c_long(10**10)):
        raise ArithmeticError("MPFR must support wide exponents")
    for name, minimum, maximum, low, high in [
        *[(f"fixed{b}", 0, 0, -2**(b-1), 2**(b-1)-1) for b in [32, 64, 96, 128, 256]],
        ("numeric", 0, 0, 1-10**76, 10**76-1),
        ("compact", -128, 127, -2**55, 2**55-1),
        ("dotnet", 0, 28, 1-2**96, 2**96-1),
        *[(f"scaled{b}", I32_MIN, I32_MAX, -2**(b-1), 2**(b-1)-1) for b in [96, 128, 256]],
    ]:
        for coeff, scale, n in cases(minimum, maximum, low, high):
            for degree in [n, -n]:
                vector(name, coeff, scale, degree, minimum, maximum, low, high)
