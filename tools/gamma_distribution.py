"""mpmath 1.3.0 reference for the density and the two direct probability tails.

python3 tools/gamma_distribution.py > crates/numkit/tests/gamma_distribution.txt
"""
import mpmath as mp


def evaluate(shape, scale, x, precision):
    with mp.workdps(precision):
        a, b, value = map(mp.mpf, (shape, scale, x))
        z = value / b
        density = z**(a - 1) * mp.exp(-z) / (b * mp.gamma(a))
        lower = mp.gammainc(a, 0, z, regularized=True)
        upper = mp.gammainc(a, z, mp.inf, regularized=True)
        return [mp.nstr(v, 115) for v in (density, lower, upper)]


for params in [
    ("0.5", "2", "0.25"), ("0.125", "2", "3"), ("1", "2", "200"),
    ("3.25", "2", "10"), ("4", "2", "0.125"), ("50", "2", "110"),
    ("0.333", "1.273", "0.004"), ("100", "0.0625", "7"),
    ("4.75", "7.12", "1.23"), ("2.5", "0.2", "1e-360"),
    ("1.5", "2", "4000"), ("12", "1e90", "1e91"),
]:
    values = evaluate(*params, 145)
    if values != evaluate(*params, 210):
        raise ArithmeticError("insufficient precision")
    print(*params, *values)
