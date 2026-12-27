"""mpmath 1.3.0 real series references.

python3 tools/hypergeometric.py > crates/numkit/tests/hypergeometric.txt
"""

import mpmath as mp


def evaluate(params, precision):
    with mp.workdps(precision):
        *upper, c, x = map(mp.mpf, params)
        return mp.nstr(mp.hyper(upper, [c], x), 150)


with mp.workdps(270):
    zero = int((mp.besseljzero(0, 1) / 2)**2 * 10**60)
for args in [
    ("1", "1"), ("15.25", "-16"), ("-3.5", "16"), ("-15.999", "-16"),
    ("0.25", "1e-60"), ("1", f"-{zero}e-60"), ("1", f"-{zero+1}e-60"),
    ("0.5", "1.5", "-4"), ("2.5", "2.5", "-16"),
    ("16", "-15.99", "16"), ("-14.25", "-1.0000000000001", "-15"),
    ("-0.01", "0.001", "0.5"), ("0.75", "0.25", "1e-55"),
    ("1", "1", "2", "0.5"), ("1", "1", "2", "-0.5"),
    ("-2.25", "-7.5", "1.5", "0.25"), ("0.125", "0.75", "-3.25", "-0.2"),
    ("16", "15.5", "-15.999", "-0.5"), ("15", "16", "-15.888", "0.5"),
    ("0.01", "0.03", "0.125", "-1e-60"),
]:
    value = evaluate(args, 270)
    if value != evaluate(args, 360):
        raise ArithmeticError(args)
    print(*args, value)
