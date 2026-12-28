"""Generate decimal sine and cosine witnesses using directed MPFR and libmpdec.

Run python3 -B tools/certified_trig.py > crates/numkit/tests/certified_trig.txt.
"""

import ctypes as c
import decimal as d

from transcendental import DOWN, PI, UP, Real, endpoint, finish, lib, modes, set_decimal


def bounds(value, *, tangent=False):
    # Since log2(10) < 10/3, even at the largest adjusted exponent
    # the inputs are enclosed to much better than one absolute unit.
    bits = 22000 + (10 * max(0, value.adjusted() + 1) + 2) // 3
    a, b = Real(), Real()
    lib.mpfr_init2(c.byref(a), bits)
    lib.mpfr_init2(c.byref(b), bits)
    try:
        set_decimal(a, value, DOWN)
        set_decimal(b, value, UP)
        points = (a,) if lib.mpfr_equal_p(c.byref(a), c.byref(b)) else (a, b)
        result = []
        functions = ("sin", "cos", "tan") if tangent else ("sin", "cos")
        for op in functions:
            limits = [endpoint(op, x, r) for x in points for r in (DOWN, UP)]
            lo, hi = min(limits), max(limits)
            # Distinct zeros of each component are π apart. With equal
            # nonzero signs at both ends and width < 1, neither derivative
            # vanishes on the input interval. Both components are monotone,
            # and tangent has no pole and is strictly increasing.
            if lo <= 0 <= hi:
                raise ArithmeticError((op, value))
            result.append((lo, hi))
        return result
    finally:
        lib.mpfr_clear(c.byref(a))
        lib.mpfr_clear(c.byref(b))


def near_midpoints():
    # Inverse functions select nearby arguments only. The forward
    # oracle encloses each selected decimal independently.
    x = Real()
    lib.mpfr_init2(c.byref(x), 1024)
    try:
        with d.localcontext(prec=64):
            for op in ("asin", "acos"):
                for target in ("0.1245", "0.9995", "0.00005"):
                    set_decimal(x, d.Decimal(target), DOWN)
                    center = endpoint(op, x, DOWN)
                    yield center.next_minus()
                    yield center.next_plus()
    finally:
        lib.mpfr_clear(c.byref(x))


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        ranges = bounds(x)
        for neg in (False, True):
            fields = []
            for mode in modes:
                for i, (lo, hi) in enumerate(ranges):
                    if i == 0 and neg:
                        lo, hi = hi.copy_negate(), lo.copy_negate()
                    a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
                    if a != b:
                        raise ArithmeticError((x, neg, i, mode, a, b))
                    fields.append(a)
            print(emin, emax, p, x.copy_negate() if neg else x, *fields)


if __name__ == "__main__":
    cases(1, 0, 0, ["0.001", "0.1", "0.5", "0.9", "1", "2", "3"])
    cases(3, -2, 3, ["0.00005", "0.01", *near_midpoints()])
    with d.localcontext(prec=100):
        tie = d.Decimal("1.234565e-20")
        cases(6, -20, 20, [
            tie, tie + d.Decimal("1e-55"), tie + d.Decimal("1e-90"),
            "1e-20", "1e-25", "1.5e-25", "3e-60",
        ])
    with d.localcontext(prec=65):
        axes = [PI * k / 2 for k in (1, 2, 3, 4, 5, 12345)]
        cases(16, -383, 384, [
            *(a.next_minus() for a in axes), *(a.next_plus() for a in axes),
            "0.9999999999999999999", "1", "1.0000000000000000001",
            # At 32 places the required packed windows have 4096 and
            # 4098 digits, on either side of the 4096-digit limit.
            *("1" + "0" * (k - 1) + "1" for k in [3652, 3653]),
            "1.23456789e1023", "1e1024", "1e32840", "1e32841", "1e100001",
            "5663070068480535443168035392373115737729416826353876955399358661382106e33000",
        ])
    cases(80, -6143, 6144, ["0.125", "0.5", "0.99", "1.25", "2", "10", "1e200"])
    cases(34, -6143, 6144, [
        "1e1572864", "9" * 70 + "e1572795", "870955157319035460848404558789e1000000",
    ])
