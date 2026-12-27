"""Directed regularized incomplete gamma references using MPFR and libmpdec."""

from contextlib import contextmanager
import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes


@contextmanager
def real(value=None):
    z = Real()
    lib.mpfr_init2(c.byref(z), 2048)
    try:
        if value is not None:
            with real() as hi:
                for t, mode in ((c.byref(z), DOWN), (hi, UP)):
                    if lib.mpfr_set_str(t, value.encode(), 10, mode):
                        raise ValueError(value)
                assert lib.mpfr_equal_p(hi, c.byref(z))
        yield c.byref(z)
    finally:
        lib.mpfr_clear(c.byref(z))


def decimal(z, direction):
    assert lib.mpfr_number_p(z)
    raw = c.create_string_buffer(290)
    exp = c.c_long()
    lib.mpfr_get_str(raw, c.byref(exp), 10, 280, z, direction)
    return d.Decimal(f"{raw.value.decode()}E{exp.value - 280}")


def bounds(shape, argument):
    with real(shape) as a, real(argument) as x, real() as g, real() as q, real() as p:
        for direction, opposite in [(DOWN, UP), (UP, DOWN)]:
            lib.mpfr_gamma_inc(q, a, x, direction)
            lib.mpfr_gamma(g, a, opposite)
            lib.mpfr_div(q, q, g, direction)
            lib.mpfr_ui_sub(p, 1, q, opposite)
            yield decimal(p, opposite), decimal(q, direction)


def cases():
    for a, xs in [
        ("0.125", ("0.015625", "0.875", "1", "1.25", "15")),
        ("0.5", ("0.125", "1.5", "12.25", "300")),
        ("1", ("0.5", "1", "2", "150")),
        ("2.5", ("0.125", "2.5", "3.375", "3.5", "3.625", "35")),
        ("17", ("4", "24")),
        ("100.5", ("5", "99", "102", "330")),
        ("1000", ("820", "1001", "1250")),
    ]:
        for x in xs:
            yield a, x
    with d.localcontext(prec=400):
        tiny = str(d.Decimal(2) ** -360)
        yield tiny, "0.5"
        yield tiny, "8"
        yield "0.5", tiny
        yield tiny, tiny


def reference(lo, hi):
    assert 0 < lo <= hi < 1
    ref = d.Context(prec=170).create_decimal(lo)
    for p in (7, 34, 70):
        cx = d.Context(prec=p)
        for mode in modes:
            z = finish(cx, mode, ref)
            assert finish(cx, mode, lo) == z == finish(cx, mode, hi)
            assert z.endswith(":288")
    return ref


if __name__ == "__main__":
    for a, x in cases():
        (phi, qlo), (plo, qhi) = bounds(a, x)
        print(a, x, reference(plo, phi), reference(qlo, qhi))
