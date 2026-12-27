"""Real higher derivatives of psi, independently evaluated with mpmath 1.3.0.

python3 tools/polygamma.py > crates/numkit/tests/polygamma.txt
"""

import mpmath as mp


def evaluate(n, x, precision):
    with mp.workdps(precision):
        return mp.nstr(mp.polygamma(n, mp.mpf(x)), 165)


for order, value in [
    (1, "1"), (1, "0.03"), (1, "0.5"), (1, "2.75"), (1, "300"),
    (2, "0.15"), (2, "1"), (3, "1.5"), (4, "0.5"), (8, "2.5"),
    (13, "17.125"), (20, "100"), (31, "9999.9"), (32, "2.125"),
    (32, "127.5"), (1, "1e-42"), (2, "1e-18"),
    (12, "1.234e1000"), (7, "7.5e-1000"),
]:
    result = evaluate(order, value, 215)
    if result != evaluate(order, value, 275):
        raise ArithmeticError((order, value))
    print(order, value, result)
