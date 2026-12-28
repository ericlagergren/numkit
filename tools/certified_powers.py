"""Generate directed MPFR and libmpdec witnesses for exp2 and exp10.

Run python3 -B tools/certified_powers.py > crates/numkit/tests/certified_powers.txt.
"""

import decimal as d

from transcendental import vector


def straddles(base):
    # Only the input selection uses logarithms. MPFR encloses the actual
    # base-specific exponential at each selected decimal independently.
    with d.localcontext(prec=92):
        for target in ["1.245", "0.9995", "1.05", "0.01", "0.00005", "9995"]:
            x = d.Decimal(target).ln() / d.Decimal(base).ln()
            yield x.next_minus()
            yield x.next_plus()


def cases(base, p, emin, emax, values):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for value in values:
        print(emin, emax, end=" ")
        vector(ctx, f"exp{base}", d.Decimal(value))


if __name__ == "__main__":
    for base in (2, 10):
        cases(base, 1, 0, 0, [
            "1e-12", "-1e-12", "0.001", "-0.001", "0.5", "-0.5",
            "1.25", "-1.25", "3.75", "-3.75",
        ])
        cases(base, 3, -2, 3, [
            *straddles(base), "1.0000000001", "-1.0000000001", "0.00001",
            "-0.00001", "15.9", "-16.5",
        ])
        cases(base, 7, -95, 96, [
            "-314.25", "320.25", "-333.75", "96.125", "-100.25",
        ])
        cases(base, 34, -6143, 6144, [
            "1e-100", "-1e-100", "0.1", "-0.1", "0.9999999999",
            "2233.3125", "-14148.25",
        ])
        cases(base, 100, -999999, 999999, [
            "0.0625", "20.5", "-99999.9", "1234567.3125",
        ])
