"""mpmath 1.3.0 references for integer-order Bessel functions.

python3 tools/bessel.py > crates/numkit/tests/bessel.txt
"""

import mpmath as mp


def evaluate(n, x, precision):
    with mp.workdps(precision):
        values = [mp.besselj(n, mp.mpf(x)), mp.besseli(abs(n), mp.mpf(x))]
        if any(mp.im(v) or not mp.isfinite(v) for v in values):
            raise ValueError((n, x))
        return [mp.nstr(mp.re(v), 105) for v in values]


with mp.workdps(260):
    root = int(mp.besseljzero(0, 1) * 10**110)
for order, argument in [
    (0, "1"), (1, "1"), (2, "1"), (-3, "1.25"), (7, "-2.5"),
    (-4, "-2.5"), (-9, "-11.2"), (1, "1e-21"), (0, "1e-25"),
    (12, "0.000324"), (5, "15.5"), (15, "0.3"), (-31, "32"),
    (0, "64"), (1, "64"), (32, "64"), (64, "-64"), (128, "64"),
    (256, "64"), (-255, "-63.999"), (256, "1e-5000"),
    (0, f"{root}e-110"), (0, f"{root+1}e-110"),
]:
    result = evaluate(order, argument, 260)
    if result != evaluate(order, argument, 340):
        raise ArithmeticError("insufficient precision")
    print(order, argument, *result)
