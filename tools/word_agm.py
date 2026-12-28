"""Generate directed MPFR and libmpdec cases for BID and DPD arithmetic-geometric means.

Run python3 -B tools/word_agm.py > crates/numkit/tests/word_agm.txt.
"""

from decimal import Decimal, localcontext

from decimal_agm import cases, endpoint
from transcendental import DOWN, UP


def word_cases(p, emax):
    """Exercise format boundaries, adjacent inputs and very large exponent gaps."""
    emin = 1 - emax
    tiny = emin - p + 1
    high = emax - p + 1
    maximum = "9" * p + f"E{high}"
    least = f"1E{tiny}"
    normal = "1" + "0" * (p - 1) + f"E{tiny}"
    cases(p, emin, emax, [
        ("1", "2"),
        ("2.8", "1E-37"),
        ("3.14", "1E+45"),
        ("1", "1." + "0" * (p - 2) + "1"),
        ("1." + "0" * (p - 2) + "1", "1." + "0" * (p - 2) + "2"),
        ("1", "0." + "9" * p),
        ("9" * (p - 1) + "8", "9" * p),
        (maximum, least),
        (maximum, "7" * p + f"E{high}"),
        (least, f"2E{tiny}"),
        (normal, "9" * (p - 1) + f"E{tiny}"),
        (normal, least),
    ])


def near_boundary(c, k, target):
    """Verify the two refusal witnesses lie less than 1e-10 above C - target."""
    c *= 10**59
    k *= 10**34
    with localcontext(prec=180):
        lo = endpoint(c - k, c + k, DOWN)
        hi = endpoint(c - k, c + k, UP)
        cut = Decimal(c) - Decimal(target)
        if not cut < lo <= hi < cut + Decimal("1e-10"):
            raise ArithmeticError((c, k, lo, hi))


if __name__ == "__main__":
    near_boundary(18000000001, 6, "0.5")
    near_boundary(16000000001, 8, "1")
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        word_cases(digits, upper)
