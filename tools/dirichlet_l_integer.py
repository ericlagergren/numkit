"""Integer L-values from Acb and exact rational series, python-flint 0.9."""

from fractions import Fraction
from math import factorial, gcd

from flint import acb, arb, ctx, dirichlet_char


def exact(order, table):
    # Divide t Σχ(a) exp(−at) by (1−exp(−qt)). The coefficient
    # of t^(k+1) is (−1)^k L(−k,χ)/k!, including the principal case.
    q = len(table)
    den, values = [], []
    for j in range(2 - order):
        den.append(Fraction(-(-q)**(j + 1), factorial(j + 1)))
        moment = sum(table[a % q] * (-a)**j for a in range(1, q + 1))
        rhs = Fraction(moment, factorial(j))
        rhs -= sum(den[j - k] * v for k, v in enumerate(values))
        values.append(rhs / den[0])
    return values[-1] * (-1)**(-order) * factorial(-order)


def generate():
    # Small primitive and induced characters, including both extremes.
    for q, index, orders in [
        (1, 1, [-31, -2, -1, 0, 2]),
        (3, 2, [-32, -3, 0, 1, 3]),
        (4, 3, [-32, -1, 0, 1, 2]),
        (5, 4, [-31, -2, -1, 0, 1, 8]),
        (6, 5, [-12, 0, 1]),
        (8, 5, [-1, 1, 4]),
        (12, 1, [-1, 0, 2]),
        (12, 7, [-12, 0, 1]),
        (15, 14, [-32, 0, 7]),
        (24, 11, [-21, 0, 1]),
        (30, 1, [0, 64]),
        (31, 30, [-32, 1]),
        (32, 15, [-32, 0, 17]),
    ]:
        assert gcd(q, index) == 1
        chi = dirichlet_char(q, index)
        assert chi.order() in (1, 2)
        table = [int(chi(a).real.unique_fmpz()) for a in range(q)]
        encoded = "".join({0: "0", 1: "+", -1: "-"}[x] for x in table)
        for s in orders:
            y = acb(s).dirichlet_l(chi)
            assert y.imag.contains(0)
            if s <= 0:
                value = exact(s, table)
                assert (y.real * value.denominator).unique_fmpz() == value.numerator
                print(encoded, s, value)
            else:
                scaled = y.real * arb(10)**122
                lo = int(scaled.lower().floor().unique_fmpz())
                hi = int(scaled.upper().ceil().unique_fmpz())
                assert hi == lo + 1 and lo < scaled < hi
                print(encoded, s, f"{lo}e-122", f"{hi}e-122")


if __name__ == "__main__":
    ctx.dps = 240
    generate()
