"""Regenerate inverse Gaussian witnesses by directed forward bisection.

Run python3 -B tools/certified_gaussian_inverse.py >
    crates/numkit/tests/certified_gaussian_inverse.txt.
"""

import decimal as d

from certified_normal import bound, real
from transcendental import DOWN, UP, endpoint, finish, modes, set_decimal


def forward(op, y, direction, precision=120):
    bits = max(1024, 4 * precision + 64)
    places = precision + 40
    if op == "normal_inv":
        return bound("cdf", y, direction, bits=bits, places=places)
    with real(bits) as a:
        other = DOWN if direction == UP else UP
        set_decimal(a, y, other if op == "erfc_inv" else direction)
        return endpoint(op.removesuffix("_inv"), a, direction, bits=bits, places=places)


def compare(op, y, x, precision):
    if forward(op, y, UP, precision) < x:
        return 1 if op == "erfc_inv" else -1
    if forward(op, y, DOWN, precision) > x:
        return -1 if op == "erfc_inv" else 1
    return 0


def inverse(op, x, precision=120):
    lo, hi = d.Decimal(-2000), d.Decimal(2000)
    if compare(op, lo, x, precision) != -1 or compare(op, hi, x, precision) != 1:
        raise ArithmeticError((op, x))
    with d.localcontext(prec=precision):
        for _ in range(max(800, 4 * precision + 16)):
            mid = (lo + hi) / 2
            if not lo < mid < hi:
                break
            order = compare(op, mid, x, precision)
            if order == 0:
                break
            if order < 0:
                lo = mid
            else:
                hi = mid
    return lo, hi


def cases(p, emin, emax, op, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, traps=[], clamp=1)
    for value in inputs:
        x = d.Decimal(value)
        lo, hi = inverse(op, x)
        fields = []
        for mode in modes:
            a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if a != b or lo <= d.Decimal(a.split(":")[0]) <= hi:
                raise ArithmeticError((op, x, mode, lo, hi, a, b))
            fields.append(a)
        print(emin, emax, p, op, x, *fields)


def boundaries(op):
    ctx = d.Context(prec=65)
    for target in ("0.125", "-0.1245", "0.00995", "-0.00005"):
        x = ctx.create_decimal(forward(op, d.Decimal(target), DOWN))
        yield ctx.next_minus(x)
        yield ctx.next_plus(x)


if __name__ == "__main__":
    for op in ("erf_inv", "erfc_inv", "normal_inv"):
        cases(1, 0, 0, op, ["0.1", "0.7", "0.99999"])
        cases(3, -2, 3, op, boundaries(op))
    cases(7, -95, 96, "erf_inv", ["-1e-100", "0.5", "-0.5", "0.875", "-0.9999"])
    cases(7, -95, 96, "erfc_inv", ["1e-55", "0.5", "1.5", "1.99", "1.999999999"])
    cases(7, -95, 96, "normal_inv", ["1e-55", "0.25", "0.75", "0.999999999"])
    cases(16, -383, 384, "erf_inv", ["1e-90", "-0." + "9" * 92])
    cases(16, -383, 384, "erfc_inv", ["0." + "9" * 85, "1." + "0" * 84 + "1",
                                       "1." + "9" * 85, "1e-10000"])
    cases(16, -383, 384, "normal_inv", ["0.4" + "9" * 88, "0.5" + "0" * 87 + "1",
                                        "0." + "9" * 88, "1e-10000"])
    for op in ("erfc_inv", "normal_inv"):
        cases(34, -6143, 6144, op, ["1e-500000", "1.23e-500", "0.004"])
    cases(70, -6143, 6144, "erf_inv", ["0.9375", "-0.0625"])
    cases(70, -6143, 6144, "erfc_inv", ["1.015625", "1e-128"])
    cases(70, -6143, 6144, "normal_inv", ["1e-128", "0.99999003"])
