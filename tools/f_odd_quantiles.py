"""Measure Fisher quantiles via independent python-flint 0.9 beta bisection."""

from decimal import Decimal

from flint import arb, ctx

ctx.dps = 330


def inverse(i, j, probability):
    p = arb(probability)
    a, b = arb(i) / 2, arb(j) / 2

    def cdf(x):
        z = i * x / (i * x + j)
        return z.beta_lower(a, b, regularized=True)

    order = 2 * Decimal(probability).adjusted() // i
    while cdf(arb(10) ** order) < p:
        order += 1
    while cdf(arb(10) ** (order - 1)) > p:
        order -= 1
    unit = arb(10) ** (order - 150)
    lo, hi = 10**149, 10**150
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        value = cdf(mid * unit)
        if value < p:
            lo = mid
        else:
            assert value > p
            hi = mid
    assert cdf(lo * unit) < p < cdf(hi * unit)
    return f"{lo}e{order - 150}", f"{hi}e{order - 150}"


for df1, df2, probability in [
    (1, 1, "0.25"),
    (1, 129, "0.5"),
    (129, 1, "0.5"),
    (2, 127, "0.125"),
    (127, 2, "0.875"),
    (5, 7, "0.499999999999999999999"),
    (5, 7, "0.500000000000000000001"),
    (65, 65, "0.25"),
    (1, 9, "1e-5"),
    (11, 6, "1e-120"),
    (128, 1, "1e-5000000000"),
    (1, 128, "1e-1000000000000"),
]:
    print(df1, df2, probability, *inverse(df1, df2, probability))
