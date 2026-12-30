"""Regenerate the certified exp vectors with directed MPFR and libmpdec.

Run python3 tools/certified_exp.py > crates/numkit/tests/certified_exp.txt.
"""

import decimal as d

from transcendental import vector


def cases(p, emin, emax, inputs):
    for clamp in (0, 1):
        ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=clamp, traps=[])
        for x in inputs:
            print(emin, emax, clamp, end=" ")
            vector(ctx, "exp", d.Decimal(x))


def straddle(boundary):
    # These two finite input decimals surround ln(boundary). MPFR,
    # independently of how inputs are chosen, encloses exp at each one.
    with d.localcontext(prec=88):
        x = d.Decimal(boundary).ln()
        return x.next_minus(), x.next_plus()


if __name__ == "__main__":
    cases(1, 0, 0, ["-1e-12", "1e-12", "1", "-1", "2.25129"])
    cases(3, -2, 3, [
        *straddle("1.245"), *straddle("0.9995"), *straddle("1.05"),
        *straddle("0.01"), *straddle("0.00005"), *straddle("9995"),
        "0.000000001", "-0.000000001", "6", "-6", "11", "-12",
    ])
    cases(7, -95, 96, ["-220", "223", "224", "-233", "0.1", "-0.1"])
    cases(34, -6143, 6144, [
        "-14148", "14148", "-1", "1", "17.3125", "-17.3125", "1e-35", "-1e-35",
    ])
    cases(100, -999999, 999999, ["0.0625", "20", "-99999", "1234567"])
    for precision in (16, 17, 34, 35, 70, 71):
        # Half of the distance to the next representable value above 1.
        cases(precision, -383, 384, [f"5e-{precision}", f"-5e-{precision + 1}"])
