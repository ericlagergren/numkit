"""Emit independent directed MPFR bounds for the ordinary word kernels."""
from ctypes import byref
from decimal import Decimal, localcontext
from random import Random

from transcendental import DOWN, UP, Real, endpoint, lib


def samples():
    # All operands are dyadic and exactly representable, including the
    # arguments immediately around power-of-two dispatch boundaries.
    rng = Random(917203)
    for op in ("erf", "erfc", "gamma"):
        for k in range(-4, 9):
            for i in (-1, 0, 1):
                yield op, (Decimal(2)**k) * (1 + Decimal(i)/2**16)
        for _ in range(256):
            x = Decimal(rng.randrange(1, 65536, 2))/2**rng.randrange(9, 25)
            yield op, x
            if op != "gamma" and x < 8:
                yield op, -x


def boundaries():
    # Avoid rounding the input when forming 2^-91 and its neighbors.
    with localcontext() as ctx:
        ctx.prec = 140
        for k in [1, 2, 3, 7, 10, 14, 15, 16, 24, 25, 44, 45, 64, 128,
                  256, 512, 1024, 2048, 4096, 8192, 16384]:
            for e in [3, 17, 51, 64, 91]:
                for sign in [-1, 1]:
                    yield "gamma", Decimal(k) + sign * Decimal(2)**-e
        for e in range(1, 96):
            for op in ("erf", "erfc", "gamma"):
                yield op, Decimal(2)**-e
        for e in range(-6, 15):
            for sign in [-1, 1]:
                for p in [4, 12, 30, 50, 72]:
                    v = Decimal(2)**e * (1 + sign * Decimal(2)**-p)
                    yield "erfc", v
                    if v < 8:
                        yield "erf", v


if __name__ == "__main__":
    x = Real()
    lib.mpfr_init2(byref(x), 1024)
    try:
        for op, value in (*samples(), *boundaries()):
            # mpfr_set_str reports invalid syntax but permits rounding.
            num, den = value.as_integer_ratio()
            if den & (den - 1) or num.bit_length() > 1024:
                raise ArithmeticError(f"inexact input {value}")
            if lib.mpfr_set_str(byref(x), str(value).encode(), 10, DOWN):
                raise ArithmeticError(f"invalid input {value}")
            print(op, value, endpoint(op, x, DOWN), endpoint(op, x, UP))
    finally:
        lib.mpfr_clear(byref(x))
