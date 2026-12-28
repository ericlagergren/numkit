"""Exact rational and integer-root references for checked pairwise means.

Run python3 -B tools/fixed_means.py > crates/numkit/tests/fixed_means.txt.
"""

from fractions import Fraction
from math import isqrt


I32_MIN = -(2**31)
I32_MAX = 2**31 - 1


def rounded(value, root, mode):
    """Compare to the exact midpoint before rounding a nonnegative number."""
    n, d = value.as_integer_ratio()
    if root:
        q = isqrt(n // d)
        exact = q*q*d == n
        mid = 4*n - (2*q+1)**2*d
    else:
        q, rem = divmod(n, d)
        exact = not rem
        mid = 2*rem - d
    if exact:
        return q
    up = [
        mid > 0 or (mid == 0 and q % 2), mid >= 0, mid > 0, mid >= 0, mid > 0,
        False, True, False, True, q % 10 in (0,5),
    ]
    return q + int(up[mode])


def scaled_harmonic(m, s, n, t):
    """Work at the finer scale, handling extreme gaps by a one-sided bound."""
    if s < t:
        m, s, n, t = n, t, m, s
    gap = s-t
    if gap > 320:
        # The loss from 2m is positive and < 2m²·10^-gap < 10^-165.
        # No result can add more than 77 places at the finer scale.
        return 2*m-Fraction(1,10**100), s, None
    value = Fraction(2*m*n*10**gap, m+n*10**gap)
    num, den = value.as_integer_ratio()
    extra = 0
    while den > 1:
        if den % 2 == 0:
            den //= 2
            num *= 5
        elif den % 5 == 0:
            den //= 5
            num *= 2
        else:
            return value, s, None
        extra += 1
    scale = s+extra
    while scale > t and num % 10 == 0:
        num //= 10
        scale -= 1
    return value, s, scale


def answer(m, s, n, t, root, mode, limit, minimum, maximum):
    if m == 0 or n == 0:
        return "0:0"
    if root:
        scale = (s+t+1)//2
        value = m*n*10**(2*scale-s-t)
        preferred = scale if isqrt(value)**2 == value else None
    else:
        value, scale, preferred = scaled_harmonic(m,s,n,t)
    # Each magnitude at this scale is in [1,4·limit]. Search the
    # finest permitted scale with a fitting result after rounding.
    top = min(maximum, scale+len(str(limit)))
    if preferred is not None:
        top = min(top, preferred)
    for target in range(top, max(minimum, min(top,scale-1))-1, -1):
        p = (target-scale) * (2 if root else 1)
        factor = Fraction(10)**p
        q = rounded(value*factor, root, mode)
        if q <= limit:
            return f"{q}:{target}"
    raise ArithmeticError((m,s,n,t,root,mode))


def cases(limit, minimum, maximum):
    for m, n in [(0,0),(0,limit),(1,2),(1,3),(3,5),(5,15),(9,16),(27,100),
                 (limit,limit),(limit-1,limit),(limit-2,limit-1),(limit,limit//2)]:
        yield m,0,n,0
    if maximum == minimum:
        return
    for pair in [(10,1,1,0), (100,2,1,0), (16,2,25,1), (125,3,80,1),
                 (limit,maximum,limit,minimum), (limit,maximum,limit-1,maximum),
                 (limit-2,maximum,limit-1,maximum), (1,maximum,3,maximum), (1,minimum,2,minimum),
                 (limit,minimum,limit-1,minimum), (5,maximum,1,minimum)]:
        yield pair
    if maximum >= 81:
        for gap in (78,79,80,81):
            yield limit, gap, limit-2, 0
            yield 5, gap, 1, 0
            yield limit, gap+len(str(limit))-1, 1, 0
            yield 1, gap-len(str(limit))+1, limit, 0


if __name__ == "__main__":
    for name, limit, minimum, maximum in [
        *[(f"fixed{bits}", 2**(bits-1)-1, 0, 0) for bits in [32,64,96,128,256]],
        ("numeric", 10**76-1, 0, 0),
        ("compact", 2**55-1, -128, 127),
        ("dotnet", 2**96-1, 0, 28),
        *[(f"scaled{bits}", 2**(bits-1)-1, I32_MIN, I32_MAX) for bits in [96,128,256]],
    ]:
        for pair in cases(limit, minimum, maximum):
            results = [answer(*pair, root, mode, limit, minimum, maximum)
                       for root in (True,False) for mode in range(10)]
            print(name, *pair, *results)
