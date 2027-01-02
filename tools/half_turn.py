"""Directed references for Context half-turn operations, using MPFR 4.2."""

from contextlib import contextmanager
import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


@contextmanager
def real():
    z = Real()
    lib.mpfr_init2(c.byref(z), 2048)
    try:
        yield c.byref(z)
    finally:
        lib.mpfr_clear(c.byref(z))


def exact(z, value):
    with real() as upper:
        for t, mode in ((z, DOWN), (upper, UP)):
            if lib.mpfr_set_str(t, value.encode(), 10, mode):
                raise ValueError(value)
        assert lib.mpfr_equal_p(z, upper)


def endpoint(op, a, b, mode):
    with real() as x, real() as y, real() as z:
        exact(x, a)
        if op == "atan2pi":
            exact(y, b)
            lib.mpfr_atan2pi(z, x, y, mode)
        elif op == "sincpi":
            # Positive denominator. Choose its endpoint according to the
            # sign of sin(π|x|) and the requested direction of the quotient.
            lib.mpfr_abs(x, x, mode)
            lib.mpfr_sinpi(z, x, mode)
            other = UP if mode == DOWN else DOWN
            denominator = mode if lib.mpfr_sgn(z) < 0 else other
            lib.mpfr_const_pi(y, denominator)
            lib.mpfr_mul(y, x, y, denominator)
            lib.mpfr_div(z, z, y, mode)
        else:
            getattr(lib, "mpfr_" + op)(z, x, mode)
        assert lib.mpfr_number_p(z)
        raw = c.create_string_buffer(190)
        exponent = c.c_long()
        lib.mpfr_get_str(raw, c.byref(exponent), 10, 180, z, mode)
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - 180}")


def cases():
    with d.localcontext(prec=600):
        h = d.Decimal(2) ** -360
        for op in ("tanpi", "asinpi", "acospi", "atanpi", "sincpi"):
            for a in ("-0.875", "-0.125", "0.375", "0.625"):
                yield op, a, "-"
        for sign in (1, -1):
            delta = sign * h
            for k in ("0.25", "0.5", "-1.5", "-10"):
                yield "tanpi", str(d.Decimal(k) + delta), "-"
            for op in ("asinpi", "acospi"):
                yield op, str(sign * (1 - h)), "-"
                yield op, str(delta), "-"
                yield op, str(sign * d.Decimal("0.5")), "-"
            yield "atanpi", str(1 + delta), "-"
            yield "atanpi", str(sign * 2**360), "-"
            yield "sincpi", str(1 + delta), "-"
            yield "sincpi", str(sign * d.Decimal(2) ** -210), "-"
            for b in (1, -1):
                for a in (delta, 1 + delta, sign * 2**360, 2 * sign):
                    yield "atan2pi", str(a), str(b)
        for op in ("tanpi", "sincpi"):
            yield op, str(d.Decimal(10) ** 300 + d.Decimal("0.125")), "-"


if __name__ == "__main__":
    for op, x, y in cases():
        lo, hi = [endpoint(op, x, y, direction) for direction in (DOWN, UP)]
        ref = d.Context(prec=150).create_decimal(lo)
        for p in (1, 7, 34, 100):
            cx = d.Context(prec=p)
            for mode in modes:
                result = finish(cx, mode, lo)
                assert finish(cx, mode, hi) == result == finish(cx, mode, ref)
                assert result.endswith(":288")
        print(op, x, y, ref)
