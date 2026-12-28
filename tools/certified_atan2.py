"""Regenerate directed polar-angle witnesses with MPFR and libmpdec.

Run python3 -B tools/certified_atan2.py > crates/numkit/tests/certified_atan2.txt.
"""

import decimal as d

from transcendental import vector


def cases(p, emin, emax, pairs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for y, x in pairs:
        # The harness loads the second operand once at 1024 bits.
        # Choose small dyadics so this step is exact in binary.
        a, b = d.Decimal(y), d.Decimal(x)
        n, m = b.as_integer_ratio()
        if not (0 < n.bit_length() <= 1024 and m.bit_count() == 1):
            raise ValueError("second argument must be exactly representable")
        for v in (a, a.copy_negate()):
            for u in (b, b.copy_negate()):
                print(emin, emax, end=" ")
                vector(ctx, "atan2/" + str(u), v)


if __name__ == "__main__":
    cases(1, 0, 0, [(1, 2), (4, 3), (1, 1), ("0.001", 8)])
    cases(3, -2, 3, [
        ("0.0001", 2), ("0.0003", 2), ("0.00030000001", 2), ("0.03", 3),
    ])
    with d.localcontext(prec=100):
        tie = d.Decimal("1.234565e-20") * 3
        cases(6, -20, 20, [
            (tie, 3), (tie - d.Decimal("1e-55"), 3),
            (tie + d.Decimal("1e-55"), 3), (tie + d.Decimal("1e-90"), 3),
        ])
    cases(16, -383, 384, [
        ("1.4999999999999999999", 3), ("1.5000000000000000001", 3),
        ("2.9999999999999999999", 3), ("3.0000000000000000001", 3),
        ("5.9999999999999999999", 3), ("6.0000000000000000001", 3),
        ("1.23456789e100", "7.5"), ("1e6144", "0.125"),
    ])
    cases(80, -6143, 6144, [("0.12345", 7), (3, "0.125"), ("1e300", 2048)])
