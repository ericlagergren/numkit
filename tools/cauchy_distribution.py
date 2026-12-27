"""mpmath 1.3.0 Cauchy density and tails in the location-scale convention.

python3 tools/cauchy_distribution.py > crates/numkit/tests/cauchy_distribution.txt
"""

import mpmath as mp


def evaluate(loc, scale, x, precision):
    with mp.workdps(precision):
        mu, s, value = map(mp.mpf, (loc, scale, x))
        t = (value - mu) / s
        density = 1 / (mp.pi*s*(1+t**2))
        if abs(t) <= 1:
            z = mp.atan(t)/mp.pi
            cdf, sf = mp.mpf("0.5")+z, mp.mpf("0.5")-z
        else:
            small = mp.atan(1/abs(t))/mp.pi
            cdf, sf = (small, 1-small) if t < 0 else (1-small, small)
        return [mp.nstr(v, 150) for v in (density, cdf, sf)]


for params in [
    ("0", "1", "0"), ("2", "3", "5"), ("2", "3", "-1"),
    ("-7.125", "3.15", "-33.5"), ("0.1", "2.375", "6.75"),
    ("2", "5.75", "3.25"), ("-2", "5.75", "-3.25"),
    ("3e60", "3e50", "2e60"), ("-1e-50", "1.25e-52", "4.3e-49"),
    ("3", "0.125", "-1e-60"), ("0", "1", "1e-100"),
    ("0.75", "1.5", "1e2000"), ("0.75", "1.5", "-1e2000"),
]:
    values = evaluate(*params, 220)
    if values != evaluate(*params, 300):
        raise ArithmeticError(params)
    print(*params, *values)
