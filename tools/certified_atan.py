"""Regenerate decimal atan witnesses with directed MPFR and libmpdec.

Run python3 -B tools/certified_atan.py > crates/numkit/tests/certified_atan.txt.
"""

import decimal as d

from transcendental import vector


def near_boundaries(op="atan"):
    # The sine and cosine series only select inputs near rounding
    # boundaries. The oracle encloses each inverse independently.
    for target in ("0.1245", "0.9995", "1.245", "0.01", "0.00005"):
        with d.localcontext(prec=110):
            x = d.Decimal(target)
            sine = a = x
            cosine = b = d.Decimal(1)
            for n in range(2, 122, 2):
                a *= -(x*x) / (n * (n + 1))
                b *= -(x*x) / (n * (n - 1))
                sine += a
                cosine += b
            t = {"atan": sine / cosine, "asin": sine, "acos": cosine}[op]
        with d.localcontext(prec=86):
            yield t.next_minus()
            yield t.next_plus()


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        for signed in (x, x.copy_negate()):
            print(emin, emax, end=" ")
            vector(ctx, "atan", signed)


if __name__ == "__main__":
    cases(1, 0, 0, ["0.001", "0.1", "0.55", "1", "12"])
    cases(3, -2, 3, ["0.00005", "0.01", *near_boundaries()])
    with d.localcontext(prec=100):
        tie = d.Decimal("1.234565e-20")
        cases(6, -20, 20, [
            tie, tie + d.Decimal("1e-55"), tie + d.Decimal("1e-90"),
            "1e-20", "1e-25", "1.5e-25", "3e-60",
        ])
    cases(16, -383, 384, [
        "0.4999999999999999999", "0.5", "0.5000000000000000001",
        "0.9999999999999999999", "1", "1.0000000000000000001",
        "1.9999999999999999999", "2", "2.0000000000000000001",
        "1.23456789e100", "1e6144",
    ])
    cases(80, -6143, 6144, ["0.125", "0.5", "0.99", "1.25", "2", "10", "1e200"])
