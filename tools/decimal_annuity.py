"""Generate annuity references via MPFR 4.2 and exact fractions.

Run python3 -B tools/decimal_annuity.py > crates/numkit/tests/annuity.txt.
"""

import decimal as d
from fractions import Fraction

from decimal_compound import endpoint
from transcendental import DOWN, UP, modes


def scaled(rate, n, amount, kind, direction):
    due = kind.endswith("_due")
    kind = kind.removesuffix("_due")
    power = n if kind == "fv" else -n
    delta = Fraction(endpoint(rate, power, True, direction))
    factor = delta / Fraction(rate)
    if power < 0:
        factor = -factor
    if due:
        factor *= 1 + Fraction(rate)
    if kind == "pay":
        return Fraction(amount) / factor
    return Fraction(amount) * factor


def rounded(p, mode, bound):
    if isinstance(mode, tuple):
        mode = mode[bound < 0]
    return d.Context(prec=p, rounding=mode).divide(
        d.Decimal(bound.numerator), d.Decimal(bound.denominator)
    )


if __name__ == "__main__":
    for p, r, n, amount in [
        (5, "0.005", 6, "1000"),
        (7, "0.00001", 200000, "-35000.12"),
        (16, "-1e-12", 4294967295, "1234.56"),
        (34, "1e-40", 100000000, "25"),
        (50, "-0.0000001", 100000000, "10000"),
    ]:
        for kind in ["pv", "fv", "pay", "pv_due", "fv_due", "pay_due"]:
            ends = [scaled(r, n, amount, kind, t) for t in (DOWN, UP)]
            fields = []
            for mode in modes:
                a, b = (rounded(p, mode, v) for v in ends)
                if a != b:
                    raise ArithmeticError((p, r, n, kind, mode, a, b))
                fields.append(a)
            print(p, r, n, amount, kind, *fields)
