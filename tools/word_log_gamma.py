"""Directed MPFR log-gamma references for finite non-poles.

Run python3 -B tools/word_log_gamma.py > crates/numkit/tests/word_log_gamma.txt.
"""

import ctypes as c
import decimal as d
from fractions import Fraction
from math import comb
from pathlib import Path

from half_turn import real
from transcendental import DOWN, UP, finish, lib, modes


def check_coefficients():
    """Check both omitted terms and the constants used near one and two."""
    b = [Fraction(1)]
    for n in range(1, 61):
        b.append(-sum(comb(n + 1, k) * v for k, v in enumerate(b)) / (n + 1))
    coefficients = Path("crates/numkit/src/elementary/stirling.rs").read_text()
    for n in range(2, 60, 2):
        v = abs(b[n]) / (n * (n - 1))
        if f"({v.numerator}, {v.denominator})," not in coefficients:
            raise ArithmeticError((n, v))
    for divisor in (60 * 59 * 256**59, 60 * 256**60):
        omitted = b[60] / divisor
        if not -Fraction(1, 10**111) < omitted < 0:
            raise ArithmeticError(omitted)
    constants = Path("crates/numkit/src/elementary/constants.rs").read_text()
    for name, digits in [("EULER", 128), ("ZETA3", 129)]:
        for side in [DOWN, UP]:
            with real() as z:
                if name == "EULER":
                    lib.mpfr_const_euler(z, side)
                else:
                    lib.mpfr_zeta_ui(z, c.c_ulong(3), side)
                raw = c.create_string_buffer(180)
                exponent = c.c_long()
                lib.mpfr_get_str(raw, c.byref(exponent), 10, digits, z, DOWN)
                token = f"const {name}: U1024 = uint!({raw.value.decode()}_U1024);"
                if exponent.value != digits - 128 or token not in constants:
                    raise ArithmeticError(name)


def endpoint(x, side):
    with real() as z:
        sign = c.c_int()
        lib.mpfr_lgamma(z, c.byref(sign), x, side)
        if not lib.mpfr_number_p(z) or not lib.mpfr_sgn(z):
            raise ArithmeticError(sign.value)
        raw = c.create_string_buffer(250)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 220, z, side)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 220}"), sign.value


def bounds(source):
    """Digamma is strictly increasing between poles. Prove its sign there."""
    with real() as lo, real() as hi, real() as a, real() as b:
        for t, side in [(lo, DOWN), (hi, UP)]:
            if lib.mpfr_set_str(t, source.encode(), 10, side):
                raise ValueError(source)
        if source.startswith("-"):
            lib.mpfr_floor(a, lo)
            lib.mpfr_floor(b, hi)
            if not lib.mpfr_equal_p(a, b) or lib.mpfr_integer_p(lo) or lib.mpfr_integer_p(hi):
                raise ArithmeticError(source)
        lib.mpfr_digamma(a, lo, DOWN)
        lib.mpfr_digamma(b, hi, UP)
        if lib.mpfr_sgn(b) < 0:
            lo, hi = hi, lo
        elif lib.mpfr_sgn(a) <= 0:
            raise ArithmeticError(source)
        left, sign = endpoint(lo, DOWN)
        right, other = endpoint(hi, UP)
        if left > right or sign != other:
            raise ArithmeticError((source, left, right, sign, other))
        return left, right, sign


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    yield from (f"1E{ctx.Etiny()}", f"-1E{ctx.Etiny()}", "0.125", "-0.5", "0.5",
                "1.25", "1.5", "2.5", "-1.5", "-2.5", "-2.95", "-12.25",
                "255.5", "256", "256.25", "-256.5", "9876.25", f"1E{emax}")
    for root in ("1", "2", "-1", "-2", "-10"):
        yield str(ctx.next_minus(d.Decimal(root)))
        yield str(ctx.next_plus(d.Decimal(root)))
    yield "-" + "9" * (p - 1) + ".5"
    if p >= 34:
        yield "1." + "0" * 29 + "1"
        yield "1." + "0" * 28 + "11"


if __name__ == "__main__":
    check_coefficients()
    for p, emax in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        for source in cases(p, emax):
            if ctx.create_decimal(source) != d.Decimal(source):
                raise ValueError((p, source))
            lo, hi, sign = bounds(source)
            fields = []
            for mode in modes:
                left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
                if left != right:
                    raise ArithmeticError((p, source, mode, left, right))
                fields.append(left)
            print(p, source, sign, *fields)
