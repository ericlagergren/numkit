"""Generate adaptive MPFR references for high-precision Decimal series.

Run python3 -B tools/certified_series_vectors.py odd > crates/numkit/tests/series_odd.txt.
Inputs are parsed exactly as decimal strings. MPFR is used only for
outward enclosures. libmpdec supplies the decimal values and conditions.
"""

import argparse
import ctypes as c
import decimal as d
import hashlib

from transcendental import DOWN, PI, UP, Real, finish, lib, modes, set_decimal


def decimal_endpoint(result, digits, direction):
    if not lib.mpfr_number_p(c.byref(result)):
        raise ArithmeticError("nonfinite MPFR endpoint")
    buffer = c.create_string_buffer(digits + 2)
    exponent = c.c_long()
    lib.mpfr_get_str(
        buffer, c.byref(exponent), 10, c.c_size_t(digits), c.byref(result), direction
    )
    return d.Decimal(f"{buffer.value.decode()}E{exponent.value - digits}")


def enclosure(op, value, digits):
    lo, hi, lower, upper, width = values = tuple(Real() for _ in range(5))
    for x in values:
        lib.mpfr_init2(c.byref(x), c.c_long(4 * digits))
    try:
        set_decimal(lo, value, DOWN)
        set_decimal(hi, value, UP)
        if op == "atan2/-1":
            # atan2(y, -1) decreases away from its branch cut at zero.
            if not value:
                raise ValueError("atan2 fixture at the branch cut")
            lib.mpfr_set_si(c.byref(width), c.c_long(-1), DOWN)
            lib.mpfr_atan2(c.byref(lower), c.byref(hi), c.byref(width), DOWN)
            lib.mpfr_atan2(c.byref(upper), c.byref(lo), c.byref(width), UP)
            return decimal_endpoint(lower, digits, DOWN), decimal_endpoint(upper, digits, UP)

        eval_mpfr = getattr(lib, "mpfr_" + op)
        if op == "erfc":
            lo, hi = hi, lo  # The complementary error function decreases.
        eval_mpfr(c.byref(lower), c.byref(lo), DOWN)
        if op in ("sin", "cos"):
            # Both functions are 1-Lipschitz, including across quadrant
            # boundaries. Evaluate at lo and widen by the directed width.
            eval_mpfr(c.byref(upper), c.byref(lo), UP)
            lib.mpfr_sub(c.byref(width), c.byref(hi), c.byref(lo), UP)
            lib.mpfr_sub(c.byref(lower), c.byref(lower), c.byref(width), DOWN)
            lib.mpfr_add(c.byref(upper), c.byref(upper), c.byref(width), UP)
        else:
            eval_mpfr(c.byref(upper), c.byref(hi), UP)
        return decimal_endpoint(lower, digits, DOWN), decimal_endpoint(upper, digits, UP)
    finally:
        for x in values:
            lib.mpfr_clear(c.byref(x))


def references(op, value, precision, emax=6144):
    # Start with room for more digits than the input or target result.
    # Cancellation and rounding boundaries can require a finer enclosure.
    digits = max(precision, len(value.as_tuple().digits)) + 32
    ctx = d.Context(prec=precision, Emin=1 - emax, Emax=emax, traps=[])
    while True:
        lo, hi = enclosure(op, value, digits)
        lower = [finish(ctx, mode, lo) for mode in modes]
        upper = [finish(ctx, mode, hi) for mode in modes]
        if lower == upper:
            return lower
        digits *= 2


def compact(projected):
    # Preserve the mode-to-result mapping without duplicating long coefficients.
    distinct = list(dict.fromkeys(projected))
    indices = "".join(str(distinct.index(v)) for v in projected)
    return (indices, *distinct)


def odd_cases():
    for op, value in [
        ("log", "1.5"),  # Existing reciprocal path.
        ("log", "1.7"),  # The kernel must accept 7/27.
        ("log", "0.76"),  # Negative logarithm with decade and binary reduction.
        ("atan", "0.37"),
        ("atan", "0.373"),  # The reciprocal-only decomposition exceeds u32.
        ("atan", "-0.84"),  # Negative result after the pi/4 transformation.
    ]:
        yield 1400, 6144, op, value


def dense(seed, length):
    """A reproducible decimal digit string without a short repeating period."""
    return "".join(str(byte % 10) for byte in hashlib.shake_128(seed).digest(length))


def log_cases():
    yield 1440, 6144, "log", "1.8" + dense(b"log", 1540)
    yield 1440, 6144, "log10", "4.3" + dense(b"log10", 1510) + "e-50"
    # Deep cancellation with both signs and a subnormal destination.
    yield 1420, 128, "log", "1." + "0" * 185 + "37"
    yield 1420, 128, "log", "0." + "9" * 183 + "58"
    yield 1420, 6144, "log1p", "-0." + "9" * 186 + "27"


def trig_cases():
    yield 1440, 6144, "sin_cos", "-0.7" + dense(b"sin_cos", 1530)
    yield 1400, 6144, "sin_cos", "7.25e401"
    with d.localcontext(prec=100):
        close_to_axis = -(PI / 2 + d.Decimal("1e-70"))
    yield 1400, 6144, "sin_cos", str(close_to_axis)
    yield 1400, 128, "sin_cos", "1e-189"


def atan_cases():
    yield 1440, 6144, "atan", "-0.37" + dense(b"atan/direct", 1500)
    yield 1440, 6144, "atan", "0.86" + dense(b"atan/quarter", 1530)
    yield 1440, 6144, "atan", "-2.38" + dense(b"atan/reciprocal", 1540)
    yield 1400, 6144, "atan2/-1", "0.41" + dense(b"atan2", 1400)


def gaussian_cases():
    yield 1400, 6144, "erf", "0.1"
    yield 1400, 6144, "erf", "1"
    yield 1400, 6144, "erfc", "-0.7"
    yield 1400, 6144, "erfc", "0.5"
    yield 1440, 6144, "erf", "-0.7" + dense(b"erf", 1520)
    yield 1440, 6144, "erfc", "0.9" + dense(b"erfc/positive", 1530)
    yield 1440, 6144, "erfc", "-0.9" + dense(b"erfc/negative", 1530)


def main():
    datasets = {
        "odd": odd_cases, "log": log_cases, "trig": trig_cases,
        "atan": atan_cases, "gaussian": gaussian_cases,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=datasets)
    for p, emax, op, value in datasets[parser.parse_args().dataset]():
        operand = d.Decimal(value)
        if op == "sin_cos":
            sin = references("sin", operand, p, emax)
            cos = references("cos", operand, p, emax)
            projected = [f"{a},{b}" for a, b in zip(sin, cos)]
        else:
            projected = references(op, operand, p, emax)
        print(p, emax, op, value, *compact(projected))


if __name__ == "__main__":
    main()
