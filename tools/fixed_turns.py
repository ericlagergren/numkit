"""Generate fixed half-turn vectors with GNU MPFR 4.2 and libmpdec.

Run python3 -B tools/fixed_turns.py > crates/numkit/tests/fixed_turns.txt.
Use --sinc to generate fixed_sinc.txt.
"""

import argparse
import ctypes as c
import decimal as d
from fractions import Fraction
from pathlib import Path
import re

from half_turn import real
from transcendental import DOWN, UP, lib, modes


I32_MIN = -(2**31)
I32_MAX = 2**31-1


def verify_pi():
    """Enclose π by consecutive alternating partial sums of Machin's identity."""
    def atan(q):
        lo = sum(Fraction((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(120))
        return lo, lo + Fraction(1, 241*q**241)

    a, b = atan(5)
    c, e = atan(239)
    text = Path("crates/numkit/src/elementary/constants.rs").read_text()
    pi = int(re.search(r"const PI_FINE: U1024 = uint!\((\d+)_U1024\);", text)[1])
    if not pi < (16*a-4*e)*10**150 < (16*b-4*c)*10**150 < pi+1:
        raise ArithmeticError("PI_FINE is not the 150-place floor of π")


def endpoint(op, x, q, side, sinc=False):
    """Evaluate at a directed input endpoint in the same open half-period."""
    with real() as z, real() as cut:
        if lib.mpfr_set_str(z, str(x).encode(), 10, side):
            raise ValueError(x)
        for i in (q, q+1):
            if lib.mpfr_set_str(cut, str(i).encode(), 10, DOWN):
                raise ValueError(i)
            if lib.mpfr_div_2ui(cut, cut, c.c_ulong(1), DOWN):
                raise ArithmeticError("inexact axis")
            cmp = lib.mpfr_cmp(z, cut)
            # Sinc may use the exact numerator ±1 at a half-integer.
            if sinc and i == q and not cmp and 2*Fraction(x) == q:
                continue
            if (i == q and cmp <= 0) or (i != q and cmp >= 0):
                raise ArithmeticError((op, x, q, side))
        # The derivative sign is constant between consecutive half-integers.
        decreasing = ((op == "sinpi" and q % 4 in (1, 2))
                      or (op == "cospi" and q % 4 in (0, 1)))
        if decreasing:
            side = UP if side == DOWN else DOWN
        getattr(lib, "mpfr_" + op)(z, z, side)
        if sinc:
            # Positive denominator. Opposite direction to a positive
            # numerator, same direction as a negative numerator.
            reverse = UP if side == DOWN else DOWN
            den = reverse if lib.mpfr_sgn(z) > 0 else side
            with real() as pi:
                if lib.mpfr_set_str(cut, str(x).encode(), 10, den):
                    raise ValueError(x)
                lib.mpfr_const_pi(pi, den)
                lib.mpfr_mul(cut, cut, pi, den)
                lib.mpfr_div(z, z, cut, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((op, x))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def bounds(op, x):
    """Exact signed axes and tangent quarters. A pole has no finite value."""
    if op == "sincpi":
        if x == x.to_integral_value():
            return [d.Decimal(int(not x))], 0
        x = x.copy_abs()
        q = int(2*Fraction(x))
        return [endpoint("sinpi", x, q, side, True) for side in (DOWN, UP)], None
    if not x and op != "cospi":
        return [x], -x.as_tuple().exponent
    q, r = divmod(2*Fraction(x), 1)
    if not r:
        if op == "cospi":
            return [d.Decimal((1, 0, -1, 0)[q % 4])], 0
        if q % 2:
            if op == "tanpi":
                return [], None
            return [d.Decimal(1 if q % 4 == 1 else -1)], 0
        neg = x.is_signed() ^ (op == "tanpi" and q % 4 == 2)
        return [d.Decimal("-0" if neg else "0")], 0
    if op == "tanpi" and r == Fraction(1, 2):
        return [d.Decimal(-1 if q % 2 else 1)], 0
    return [endpoint(op, x, q, side) for side in (DOWN, UP)], None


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
        values, preferred = bounds(op, x)
        for mode in modes:
            projected = {project(y, preferred, mode, name, *limits) for y in values}
            if len(projected) > 1:
                raise ArithmeticError((op, name, x, mode, projected))
            results.append(projected.pop() if projected else "pole")
    print(name, coeff, scale, *results)


def cases(minimum, maximum, limit):
    for m in (0, 1, -1, 2, -2, limit, -limit):
        yield m, 0
    if minimum == maximum:
        return
    yield 0, 2
    digits = len(str(limit)) - 1
    s = min(digits, maximum)
    for sign in (-1, 1):
        for m in (1, 5, 10, 12, 15, 19):
            yield sign*m, 1
        for m in (25, 75, 125, 175):
            yield sign*m, 2
        # The finest available neighbors of a half-integer and a quarter.
        for center in (10**s // 2, 10**s // 4, 10**s):
            for delta in (-1, 1):
                yield sign*(center+delta), s
        if digits+1 <= maximum and 5*10**digits < limit:
            for delta in (-1, 0, 1):
                yield sign*(5*10**digits+delta), digits+1
        # Exercise the high limbs of the quotient.
        high = (limit//100-1)*100
        for m in (limit, high+49, high+50, high+51):
            yield sign*m, 2
        for k in (42, 43, 44, 120):
            if maximum >= k:
                yield sign, k
            if maximum >= k+digits:
                yield sign*limit, k+digits
        if minimum <= -5:
            yield sign*limit, -5


def near_integers(maximum, limit):
    for s in (14, 28, 32, 33, 34, 38, 65, 70, 75, 76):
        if s > maximum:
            continue
        for k in (1, 2, 3, 10):
            for delta in (-1, 1):
                m = k*10**s + delta
                if m <= limit:
                    yield m, s
                    yield -m, s


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sinc", action="store_true")
    sinc = parser.parse_args().sinc
    operations = ("sincpi",) if sinc else ("sinpi", "cospi", "tanpi")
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
                vector(operations, name, *row, minimum, maximum, limit)
            if sinc:
                for row in near_integers(maximum, limit):
                    vector(operations, name, *row, minimum, maximum, limit)
