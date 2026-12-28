"""Regenerate fixed_agm.txt with directed MPFR and decimal rounding."""

import ctypes as c
import decimal as d

from fixed_means import I32_MAX, I32_MIN, cases
from half_turn import real
from transcendental import DOWN, UP, lib, modes


def directed(x, y, side):
    """Monotonicity allows the same direction at every step."""
    with real() as a, real() as b, real() as z:
        for t, value in ((a, x), (b, y)):
            if lib.mpfr_set_str(t, str(value).encode(), 10, side):
                raise ValueError(value)
            if not lib.mpfr_number_p(t) or lib.mpfr_zero_p(t):
                raise ArithmeticError(value)
        lib.mpfr_agm(z, a, b, side)
        if not lib.mpfr_number_p(z) or lib.mpfr_zero_p(z):
            raise ArithmeticError((x, y))
        digits = c.create_string_buffer(520)
        e = c.c_long()
        lib.mpfr_get_str(digits, c.byref(e), 10, 500, z, side)
        return d.Decimal(f"{digits.value.decode()}E{e.value-500}")


def project(z, limit, minimum, maximum, mode):
    if isinstance(mode, tuple):
        mode = mode[0]
    top = min(maximum, len(str(limit))-1-z.adjusted())
    for s in range(top, max(minimum, top-1)-1, -1):
        m = z.scaleb(s).to_integral_value(rounding=mode)
        if m <= limit:
            return f"{int(m)}:{s}"
    raise ArithmeticError(z)


def vector(name, limit, minimum, maximum, m, s, n, t):
    x, y = d.Decimal(f"{m}E{-s}"), d.Decimal(f"{n}E{-t}")
    if not x or not y:
        results = ["0:0"] * len(modes)
    elif x == y:
        results = [f"{m}:{s}" if s >= t else f"{n}:{t}"] * len(modes)
    else:
        bounds = [directed(x, y, side) for side in (DOWN, UP)]
        results = []
        for mode in modes:
            projections = {project(z, limit, minimum, maximum, mode) for z in bounds}
            if len(projections) != 1:
                raise ArithmeticError((x, y, mode, projections))
            results.append(projections.pop())
    print(name, m, s, n, t, *results)


def inputs(*limits):
    yield from cases(*limits)
    limit, minimum, maximum = limits
    if maximum == I32_MAX:
        for gap in (149, 150, 151, 152, 1024, 999999999):
            yield 1, gap, 5, 0
            yield limit, gap, limit, 0
        yield 1, maximum, 1, minimum
        yield 100, minimum+2, 1, minimum
        yield 100, maximum, 1, maximum-2


if __name__ == "__main__":
    # Both extreme i32 scales require wider exponents than MPFR's defaults.
    if lib.mpfr_set_emin(c.c_long(-(1 << 40))) or lib.mpfr_set_emax(c.c_long(1 << 40)):
        raise RuntimeError("MPFR needs a 64-bit exponent type")
    with d.localcontext(prec=600, Emax=10**12, Emin=-10**12):
        for name, *limits in [
            *[(f"fixed{b}", 2**(b-1)-1, 0, 0) for b in [32,64,96,128,256]],
            ("numeric", 10**76-1, 0, 0),
            ("compact", 2**55-1, -128, 127),
            ("dotnet", 2**96-1, 0, 28),
            *[(f"scaled{b}", 2**(b-1)-1, I32_MIN, I32_MAX) for b in [96,128,256]],
        ]:
            for row in inputs(*limits):
                vector(name, *limits, *row)
