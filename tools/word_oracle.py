"""Emit independent directed MPFR bounds for the ordinary word kernels."""
from ctypes import byref
from decimal import Decimal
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


if __name__ == "__main__":
    x = Real()
    lib.mpfr_init2(byref(x), 1024)
    try:
        for op, value in samples():
            if lib.mpfr_set_str(byref(x), str(value).encode(), 10, DOWN):
                raise ArithmeticError(f"inexact input {value}")
            print(op, value, endpoint(op, x, DOWN), endpoint(op, x, UP))
    finally:
        lib.mpfr_clear(byref(x))
