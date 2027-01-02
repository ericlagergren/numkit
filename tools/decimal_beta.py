"""Regenerate regularized beta vectors with mpmath 1.3.0.

Run python3 -B tools/decimal_beta.py > crates/numkit/tests/decimal_beta.txt.
"""

import decimal as d
import mpmath as mp


def reference(p, x, a, b, digits):
    ctx = d.Context(prec=p)
    with mp.workdps(digits):
        x, a, b = map(mp.mpf, (x, a, b))
        lower = mp.betainc(a, b, 0, x, regularized=True)
        upper = mp.betainc(b, a, 0, 1 - x, regularized=True)
        return [ctx.create_decimal(mp.nstr(t, digits - 10)) for t in (lower, upper)]


if __name__ == "__main__":
    for args in [
        (7, "0.25", "0.5", "0.5"),
        (16, "0.01", "2.1", "9.2"),
        (16, "1e-10", "1", "1.5"),
        (16, "0.9", "0.25", "0.75"),
        (16, "0.012", "0.0000000000000001", "0.75"),
        (16, "0.96", "1.5", "1e-14"),
        (16, "0.425", "45.5", "62"),
        (16, "0.67", "1000", "500"),
        (16, "0.2", "0.001", "0.002"),
        (34, "1e-50", "2.75", "3.5"),
        (34, "0.9999999999999999999999999999999999999999", "3.5", "2.75"),
        (34, "0.45", "3.5", "1"),
        (34, "0.1234", "1", "4.125"),
        (34, "0.35", "0.00001", "1.25"),
        (34, "0.5", "18.75", "9.25"),
        (60, "0.42", "0.5", "0.5"),
    ]:
        first = reference(*args, 220)
        second = reference(*args, 300)
        assert first == second, (args, first, second)
        print(*args, *first)
