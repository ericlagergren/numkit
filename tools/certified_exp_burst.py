"""Generate enclosure and rounding witnesses for the two decimal exp kernels.

Run python3 -B tools/certified_exp_burst.py > crates/numkit/src/math/certified_exp/burst_vectors.txt.
"""

import ctypes as c
import decimal as d
import re

from certified_exp import straddle
from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal

lib.mpfr_get_str.restype = c.c_void_p


def endpoint(x, digits, direction):
    """Use one direction for input conversion, increasing exp, and output."""
    a, b = Real(), Real()
    lib.mpfr_init2(c.byref(a), c.c_long(4 * digits))
    lib.mpfr_init2(c.byref(b), c.c_long(4 * digits))
    try:
        set_decimal(a, x, direction)
        lib.mpfr_exp(c.byref(b), c.byref(a), direction)
        if not lib.mpfr_number_p(c.byref(b)) or lib.mpfr_zero_p(c.byref(b)):
            raise ArithmeticError(f"MPFR range exceeded for {x}")
        exponent = c.c_long()
        raw = c.create_string_buffer(digits + 2)
        if not lib.mpfr_get_str(
            raw, c.byref(exponent), 10, c.c_size_t(digits), c.byref(b), direction
        ):
            raise ArithmeticError(f"MPFR decimal conversion failed for {x}")
        return d.Decimal(f"{raw.value.decode()}E{exponent.value - digits}")
    finally:
        lib.mpfr_clear(c.byref(b))
        lib.mpfr_clear(c.byref(a))


def compact(field):
    """Represent long runs such as the midpoint case's zeros as 0{count}."""
    return re.sub(r"([09])\1{63,}", lambda run: f"{run[1]}{{{len(run[0])}}}", str(field))


def cases(p, emin, emax, clamp, w, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=clamp, traps=[])
    for x in map(d.Decimal, inputs):
        # Resolve the cubic term of the 50,001-place midpoint so the
        # oracle's lower bound exceeds the exact quadratic partial sum.
        digits = max(w, -3 * x.adjusted()) + 32
        lo, hi = (endpoint(x, digits, direction) for direction in (DOWN, UP))
        if not lo < hi:
            raise ArithmeticError(f"MPFR endpoints are not ordered for {x}")
        projections = {}
        for i, mode in enumerate(modes):
            a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if a != b:
                raise ArithmeticError((x, mode, a, b))
            projections[a] = projections.get(a, 0) | (1 << i)
        fields = [f"{mask}:{pair}" for pair, mask in projections.items()]
        print(*map(compact, (p, emin, emax, clamp, w, x, lo, hi, *fields)))


if __name__ == "__main__":
    # Allow exp(±1e18) before projecting to the destination range.
    for name in ("emin_min", "emax_max"):
        getattr(lib, "mpfr_get_" + name).restype = c.c_long
    if (lib.mpfr_set_emin(c.c_long(lib.mpfr_get_emin_min())) != 0
            or lib.mpfr_set_emax(c.c_long(lib.mpfr_get_emax_max())) != 0):
        raise ArithmeticError("cannot widen MPFR exponent range")

    for clamp in (0, 1):
        cases(3, -2, 3, clamp, 112, (
            x for boundary in ("1.245", "0.9995", "0.01", "0.00005", "9995", "10000")
            for x in straddle(boundary)
        ))
    cases(16, -383, 384, 0, 112, (
        "0.123456789012345678901", "-0.123456789012345678901", "17.3125", "-17.3125",
        "5e-16", "-5e-17", "9e-1000", "-9e-1000",
        "1e18", "-1e18",
    ))
    for w in (1023, 1024, 1025):
        cases(w - 12, -383, 384, 0, w, (
            "0.731172833862963524125341256789123456789",
            "-0.731172833862963524125341256789123456789",
        ))
    # Exercise late windows and a discarded tail in a single enclosure.
    cases(16, -383, 384, 0, 1024, ("-0." + "123456789" * 117,))
    # #489: the quadratic correction lies beyond 100,000 working places.
    cases(50_001, -999_999, 999_999, 0, 100_050, ("5e-50001",))
