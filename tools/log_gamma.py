"""Generate signed log-gamma vectors with independent directed MPFR evaluations."""

import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


def bounds(value, *, derivative=False):
    x, y = Real(), Real()
    lib.mpfr_init2(c.byref(x), 4096)
    lib.mpfr_init2(c.byref(y), 4096)
    try:
        raw = str(value).encode()
        for arg, direction in ((x, DOWN), (y, UP)):
            if lib.mpfr_set_str(c.byref(arg), raw, 10, direction):
                raise ValueError(value)
        # Exact dyadic input at this precision, even around the poles.
        assert lib.mpfr_equal_p(c.byref(x), c.byref(y))
        lib.mpfr_set_prec(c.byref(y), 1024)
        result = []
        for direction in (DOWN, UP):
            sign = c.c_int()
            if derivative:
                lib.mpfr_digamma(c.byref(y), c.byref(x), direction)
            else:
                lib.mpfr_lgamma(c.byref(y), c.byref(sign), c.byref(x), direction)
            assert lib.mpfr_number_p(c.byref(y))
            buf = c.create_string_buffer(170)
            exp = c.c_long()
            lib.mpfr_get_str(buf, c.byref(exp), 10, 160, c.byref(y), direction)
            result.append((d.Decimal(f"{buf.value.decode()}E{exp.value - 160}"), sign.value))
        (lo, s), (hi, t) = result
        assert s == t and lo <= hi
        return lo, hi, s
    finally:
        for v in (x, y):
            lib.mpfr_clear(c.byref(v))


def cases():
    yield from map(d.Decimal, (
        "-100.625", "-12.5", "-3.125", "-2.5", "-1.5", "-0.5", "-0.125",
        "0.03125", "0.5", "1.5", "3.25", "5", "127.5", "1024.5", "1e20", "1e400"
    ))
    with d.localcontext(prec=1200):
        yield -(d.Decimal("1e400") + d.Decimal("0.5"))
        yield -(d.Decimal("1e400") + d.Decimal("1.5"))
        for k in (-25, -2, -1, 0, 1, 2):
            for sign in (-1, 1):
                yield k + sign * d.Decimal(2) ** -520
        # Gamma crosses -1 between these points. Resolve both sides of a
        # reflected zero of log|gamma|, about 100 decimal places apart.
        a, b = d.Decimal("-2.5"), d.Decimal("-2.25")
        for _ in range(330):
            mid = (a + b) / 2
            lo, hi, _ = bounds(mid)
            if hi < 0:
                a = mid
            else:
                assert lo > 0
                b = mid
        yield a
        yield b


if __name__ == "__main__":
    for value in cases():
        lo, hi, sign = bounds(value)
        ref = d.Context(prec=130).create_decimal(lo)
        for p in (7, 34, 100):
            cx = d.Context(prec=p)
            for mode in modes:
                assert finish(cx, mode, lo) == finish(cx, mode, hi) == finish(cx, mode, ref)
        print(value, sign, ref)
