"""Generate version 1 decimal endpoint fixtures. See ../../docs/real/EVIDENCE.md."""

from fractions import Fraction

import flint
from flint import arb, ctx

BITS = 640
PLACES = 140
SCALE = 10**PLACES


def references():
    """Use exact integers and fractions for every input."""
    yield "rational", (Fraction(-7, 3) + Fraction(5, 6)) * Fraction(2, 7)
    yield "cancellation", Fraction(-2, (10**50 + 1) - 10**50)
    for offset, name in [(-1, "below_tie"), (0, "tie"), (1, "above_tie")]:
        yield name, Fraction(249, 200) + Fraction(offset, 10**20)

    pi, e = arb.pi(), arb.const_e()
    yield "pi", pi
    yield "e", e
    yield "root", arb(2).sqrt()
    yield "surd", (1 + arb(5).sqrt()) / 2
    yield "exp_negative", arb(-15).exp()
    yield "ln_near_one", (1 + arb(1) / 10**24).log()
    yield "sin_edge", arb(2**31).sin()
    yield "cos_ratio", (arb(-17) / 3).cos()
    yield "tan_one", arb(1).tan()
    yield "tan_two", arb(2).tan()
    near_one = 1 - arb(1) / 10**36
    yield "atan_small", (arb(-1) / 4).atan()
    yield "atan_three_quarters", (arb(3) / 4).atan()
    yield "atan_large", arb(-(10**80)).atan()
    yield "asin_half", (arb(1) / 2).asin()
    yield "asin_one", arb(1).asin()
    yield "asin_edge", (-near_one).asin()
    yield "acos_negative_half", (arb(-1) / 2).acos()
    yield "acos_edge", near_one.acos()
    yield "sinh_negative", (arb(-17) / 3).sinh()
    yield "cosh_small", (arb(1) / 10**12).cosh()
    yield "tanh_positive", arb(15).tanh()
    yield "balance", 100 * (arb(1) / 20).exp()
    yield "power_gap", e**pi - pi**e


def dyadic(endpoint):
    """An outward binary endpoint is a singleton with exact rational value."""
    if not endpoint.is_finite() or not endpoint.is_exact():
        raise ValueError(endpoint)
    ratio = endpoint.fmpq()
    return Fraction(int(ratio.p), int(ratio.q))


def decimal(coefficient):
    whole, part = divmod(abs(coefficient), SCALE)
    sign = "-" if coefficient < 0 else ""
    return f"{sign}{whole}.{part:0{PLACES}d}".rstrip("0").rstrip(".")


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# v1 python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# case source lower upper")
    for name, value in references():
        if isinstance(value, Fraction):
            kind, lo, hi = "exact", value, value
        else:
            kind = "arb"
            lo, hi = dyadic(value.lower()), dyadic(value.upper())
        # Floor division on signed integers also handles negative endpoints.
        left = (lo.numerator * SCALE) // lo.denominator
        right = -((-hi.numerator * SCALE) // hi.denominator)
        a, b = decimal(left), decimal(right)
        if not (Fraction(a) <= lo <= hi <= Fraction(b) and right - left <= 1):
            raise ValueError(f"invalid or insufficiently tight bounds for {name}")
        print(name, kind, a, b)


if __name__ == "__main__":
    main()
