"""Regenerate beta quantiles using mpmath 1.3.0 and direct bisection.

Run python3 -B tools/inverse_beta.py > crates/numkit/tests/inverse_beta.txt.
"""

import decimal
import mpmath as mp


def reference(digits, precision, p, a, b, upper):
    with mp.workdps(digits):
        p, a, b = map(mp.mpf, (p, a, b))
        left, right = mp.mpf(0), mp.mpf(1)
        for _ in range(5 * digits):
            x = (left + right) / 2
            if x == left or x == right:
                break
            if upper:
                below = mp.betainc(b, a, 0, 1 - x, regularized=True) > p
            else:
                below = mp.betainc(a, b, 0, x, regularized=True) < p
            if below:
                left = x
            else:
                right = x
        ctx = decimal.Context(prec=precision)
        lo, hi = [ctx.create_decimal(mp.nstr(n, digits - 10)) for n in (left, right)]
        assert lo == hi
        return lo


if __name__ == "__main__":
    for args in [
        (7, "0.125", "0.5", "0.5"),
        (16, "0.2", "2.1", "9.2"),
        (16, "0.9", "4.25", "0.125"),
        (24, "0.45", "0.0625", "1.5"),
        (34, "0.4", "12.5", "23.125"),
        (34, "1e-25", "1", "4.125"),
        (48, "1e-80", "2.75", "3.5"),
        (60, "0.333333333333333", "0.5", "0.5"),
        (80, "1e-120", "4.75", "3.25"),
        (128, "0.42", "5.5", "6.75"),
    ]:
        results = []
        for upper in (False, True):
            low = reference(155, *args, upper)
            high = reference(210, *args, upper)
            assert low == high, (args, upper, low, high)
            results.append(high)
        print(*args, *results)
