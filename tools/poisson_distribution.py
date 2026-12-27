"""mpmath 1.3.0 Poisson mass, both direct tails and interior quantile probes.

python3 tools/poisson_distribution.py > crates/numkit/tests/poisson_distribution.txt
"""

import mpmath as mp


def evaluate(rate, k, precision):
    with mp.workdps(precision):
        r = mp.mpf(rate)
        mass = mp.exp(-r)*r**k / mp.factorial(k)
        cdf = mp.gammainc(k+1, r, mp.inf, regularized=True)
        sf = mp.gammainc(k+1, 0, r, regularized=True)
        # Both inverse probes lie halfway inside the jump at k.
        values = (mass, cdf, sf, cdf - mass/2, sf + mass/2)
        return [mp.nstr(v, 130) for v in values]


for rate, k in [
    ("0.125", 0), ("0.125", 3), ("2.5", 0), ("2.5", 2), ("7.125", 6),
    ("16.75", 18), ("53", 90), ("125", 112), ("1e-150", 4),
    ("3.25", 500), ("1000", 100), ("4096", 0),
]:
    values = evaluate(rate, k, 180)
    if values != evaluate(rate, k, 245):
        raise ArithmeticError((rate, k))
    print(rate, k, *values)
