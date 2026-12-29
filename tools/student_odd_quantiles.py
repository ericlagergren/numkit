"""Bracket odd Student t quantiles with python-flint 0.9 incomplete beta."""

from decimal import Decimal

from flint import arb, ctx

ctx.dps = 330


def inverse(df, probability):
    q = arb(probability)
    half = arb(1) / 2
    a = half * df

    def tail(t):
        z = df / (df + t * t)
        return z.beta_lower(a, half, regularized=True) / 2

    # An independent power-of-ten search. Check both final inequalities.
    order = -Decimal(probability).adjusted() // df
    while tail(arb(10) ** order) > q:
        order += 1
    while tail(arb(10) ** (order - 1)) < q:
        order -= 1
    unit = arb(10) ** (order - 150)
    lo, hi = 10**149, 10**150
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        t = tail(mid * unit)
        if t > q:
            lo = mid
        else:
            assert t < q
            hi = mid
    assert tail(lo * unit) > q > tail(hi * unit)
    return f"{lo}e{order - 150}", f"{hi}e{order - 150}"


for df, probability in [
    (1, "0.125"),
    (3, "0.49"),
    (5, "0.375"),
    (7, "0.3749999999"),
    (9, "0.3750000001"),
    (17, "0.025"),
    (31, "1e-80"),
    (63, "2.296872536329e-11"),
    (63, "2.296872536330e-11"),
    (63, "1e-7680"),
    (3, "1e-5000000000"),
    (1, "1e-1000000000000"),
]:
    print(df, probability, *inverse(df, probability))
