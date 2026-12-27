"""Generate arithmetic-geometric mean cases with directed MPFR and libmpdec.

Run python3 -B tools/decimal_agm.py > crates/numkit/tests/decimal_agm.txt.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


def endpoint(x, y, direction):
    """AGM increases in both arguments, so every step rounds the same way."""
    a, b = Real(), Real()
    for v in (a, b):
        lib.mpfr_init2(c.byref(v), 1024)
    try:
        for dest, value in ((a, x), (b, y)):
            if lib.mpfr_set_str(c.byref(dest), str(value).encode(), 10, direction):
                raise ValueError(f"Invalid AGM operand {value!r}")
        lib.mpfr_agm(c.byref(a), c.byref(a), c.byref(b), direction)
        if not lib.mpfr_number_p(c.byref(a)):
            raise ArithmeticError(f"Nonfinite AGM for {x}, {y}")
        digits = c.create_string_buffer(170)
        exponent = c.c_long()
        lib.mpfr_get_str(digits, c.byref(exponent), 10, 160, c.byref(a), direction)
        return d.Decimal(f"{digits.value.decode()}E{exponent.value - 160}")
    finally:
        lib.mpfr_clear(c.byref(a))
        lib.mpfr_clear(c.byref(b))


def cases(precision, emin, emax, pairs):
    ctx = d.Context(prec=precision, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x, y in pairs:
        lo, hi = (endpoint(x, y, direction) for direction in (DOWN, UP))
        if lo > hi:
            raise ArithmeticError(f"Reversed AGM bounds for {x}, {y}")
        fields = []
        for mode in modes:
            left, right = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if left != right:
                raise ArithmeticError((x, y, mode, left, right))
            fields.append(left)
        print(precision, emin, emax, x, y, *fields)


if __name__ == "__main__":
    cases(1, 0, 0, [("1", "2"), ("0.1", "1"), ("3", "21")])
    with d.localcontext(prec=80):
        for z in map(d.Decimal, ("1.245", "0.00005", "0.009995", "999.5", "10")):
            cases(3, -2, 2, [(z.next_minus(), z), (z, z.next_plus())])
    cases(3, -2, 2, [("800", "900"), ("1000", "2000"), ("1e-8", "2e-7")])
    for p in (7, 34, 100):
        cases(p, -6143, 6144, [
            ("1", "2"), ("1e-7", "1e35"), ("9.99e6000", "1e6000"),
            ("2e-6000", "1e-6000"), ("1.00000000001", "1"), ("9.12", "8.17"),
        ])
