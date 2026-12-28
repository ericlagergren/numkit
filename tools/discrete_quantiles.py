"""Regenerate discrete_quantiles.txt with SciPy 1.17 and python-flint 0.9.

Each row gives the law, trial count (zero for Poisson), parameter, tail,
input probability and least qualifying count. Check every adjacent pair
independently before printing it, including probes outside binary64 range.
"""

from fractions import Fraction
from math import comb

from flint import arb, ctx
from scipy.stats import binom, poisson


def binomial_tail(n, p, k, upper):
    # Sum the shorter side exactly using integer binomial coefficients.
    a, d = p.as_integer_ratio()
    if k > n // 2:
        k, a, upper = n - 1 - k, d - a, not upper
    weight = sum(comb(n, i) * a**i * (d - a)**(n-i) for i in range(k + 1))
    cdf = Fraction(weight, d**n)
    return 1 - cdf if upper else cdf


def poisson_tail(rate, k, upper):
    if k < 0:
        return arb(int(upper))
    gamma = rate.gamma_lower if upper else rate.gamma_upper
    return gamma(k + 1, regularized=1)


def check(before, at, q, upper):
    if not (at <= q < before if upper else before < q <= at):
        raise ArithmeticError((before, at, q, upper))


def emit(n, param, tail, probability, k):
    upper = tail == "sf"
    if n:
        p = Fraction(param)
        values = [binomial_tail(n, p, i, upper) for i in (k-1, k)]
        check(*values, Fraction(probability), upper)
    else:
        # Extra precision resolves cancellation in the lower gamma at λ = 4096.
        with ctx.workprec(8192):
            values = [poisson_tail(arb(param), i, upper) for i in (k-1, k)]
            check(*values, arb(probability), upper)
    print("binomial" if n else "poisson", n, param, tail, probability, k)


for n, param in [(50, "0.3"), (256, "0.625"), (4096, "0.5"),
                 (4096, "0.000030517578125"), (0, "0.125"), (0, "5.5"),
                 (0, "80"), (0, "4096")]:
    law = binom(n, float(param)) if n else poisson(float(param))
    for tail, inverse, forward in (("cdf", law.ppf, law.cdf), ("sf", law.isf, law.sf)):
        for probability in ("0.00001", "0.25", "0.9"):
            q = float(probability)
            k = int(inverse(q))
            check(forward(k-1), forward(k), q, tail == "sf")
            emit(n, param, tail, probability, k)

# Direct rare tails. At the maximum trial count the first two also
# saturate the input denominator bit budget (4096 × 16).
emit(4096, "0.000030517578125", "sf", "1e-18496", 4096)
emit(4096, "0.999969482421875", "cdf", "1e-18496", 0)
emit(0, "1e-4096", "sf", "5e-4097", 1)
emit(0, "2", "sf", "1e-2270", 1000)
emit(0, "4096", "cdf", "1e-1778", 1)
emit(0, "4096", "sf", "3e-4530", 16383)
