"""Generate adaptive MPFR references for high-precision Decimal series.

Run python3 -B tools/certified_series_vectors.py odd > crates/numkit/tests/series_odd.txt.
Inputs are parsed exactly as decimal strings. MPFR is used only for
outward enclosures. libmpdec supplies the decimal values and conditions.
"""

import argparse
import ctypes as c
import decimal as d

from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal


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
    lo, hi, lower, upper = (Real() for _ in range(4))
    values = (lo, hi, lower, upper)
    for x in values:
        lib.mpfr_init2(c.byref(x), c.c_long(4 * digits))
    try:
        set_decimal(lo, value, DOWN)
        set_decimal(hi, value, UP)
        eval_mpfr = getattr(lib, "mpfr_" + op)
        eval_mpfr(c.byref(lower), c.byref(lo), DOWN)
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


def main():
    datasets = {"odd": odd_cases}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=datasets)
    for p, emax, op, value in datasets[parser.parse_args().dataset]():
        print(p, emax, op, value, *compact(references(op, d.Decimal(value), p, emax)))


if __name__ == "__main__":
    main()
