"""Bracket half-integer Gamma quantiles using python-flint 0.9."""

from decimal import Decimal

from flint import arb, ctx

ctx.dps = 220


def inverse(df, upper, probability):
    s = arb(df) / 2
    target = arb(probability)

    def below(x):
        if upper:
            return x.gamma_upper(s, regularized=True) > target
        return x.gamma_lower(s, regularized=True) < target

    def above(x):
        if upper:
            return x.gamma_upper(s, regularized=True) < target
        return x.gamma_lower(s, regularized=True) > target

    order = 0 if upper else 2 * Decimal(probability).adjusted() // df
    while below(arb(10) ** order):
        order += 1
    while above(arb(10) ** (order - 1)):
        order -= 1
    unit = arb(10) ** (order - 70)
    lo, hi = 10**69, 10**70
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if below(mid * unit):
            lo = mid
        else:
            assert above(mid * unit)
            hi = mid
    assert below(lo * unit) and above(hi * unit)
    return f"{lo}e{order - 70}", f"{hi}e{order - 70}"


for df, upper, probability in [
    (1, False, "0.5"),
    (1, False, "1e-1000"),
    (3, False, "1e-1000"),
    (127, False, "1e-1000"),
    (127, False, "0.5"),
    (1, True, "1.122429717298292707996788844317e-29"),
    (1, True, "1.122429717298292707996788844318e-29"),
    (3, True, "0.125"),
    (63, True, "0.05"),
    (127, True, "0.25"),
    (1, True, "1e-1000"),
    (127, True, "1e-1000"),
]:
    print(df, int(upper), probability, *inverse(df, upper, probability))
