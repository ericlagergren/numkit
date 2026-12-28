"""Generate directed MPFR vectors for the certified decimal logarithms."""

import decimal as d

from transcendental import vector


def cases():
    # p=5 has deliberately narrow exponent bounds for overflow and tininess.
    for p, emax in [(5, 2), (7, 96), (16, 384), (34, 6144), (80, 6144)]:
        ctx = d.Context(prec=p, Emin=1-emax, Emax=emax, clamp=1, traps=[])
        for op in ("log", "log10"):
            with d.localcontext(prec=p + 38):
                one = d.Decimal(1)
                ten = d.Decimal(10)
                values = {
                    d.Decimal(x) for x in (
                        "2", "4", "5", "8", "10", "0.1", "0.99999991000000405",
                        "2.7e6144", "7.8e-6143", "1.01", "1.0000000000001",
                    )
                }
                values.update([one.next_minus(), one.next_plus(), ten.next_minus(), ten.next_plus()])
                # Decimal supplies only the inputs. Directed MPFR operations
                # and independent libmpdec conversions determine the answers.
                for target in [one + 5 * ten**(-p), -one - 5 * ten**(-p), d.Decimal("0.1")]:
                    x = target.exp() if op == "log" else ten**target
                    values.update([x.next_minus(), x.next_plus()])
                for x in sorted(values):
                    vector(ctx, op, x)


def straddle(target):
    # Invert the boundary with excess digits before choosing two
    # neighboring inputs. MPFR log1p independently checks them.
    with d.localcontext(prec=160):
        x = d.Decimal(target).exp() - 1
    with d.localcontext(prec=90):
        return x.next_minus(), x.next_plus()


def shifted_cases():
    for p, emax, values in [
        (5, 2, [
            *straddle("1.23455"), *straddle("-1.23455"),
            *straddle("0.1"), *straddle("-0.1"),
            *straddle("0.000005"), *straddle("-0.000005"),
            "1e-30", "-1e-30", "1e6144", "-0." + "9"*500,
        ]),
        (7, 96, [
            "1e-95", "-1e-95", "5e-102", "-5e-102",
            "1.23456789e-32", "-1.23456789e-32",
            "1.2345665e-32", "-1.2345665e-32",
            *straddle("1.2345665e-32"), *straddle("-1.2345665e-32"),
        ]),
        (16, 384, [
            "1e-12", "-1e-12", "-0.5", "1", "9", "1e31", "1e32",
            "9.99999999999999999999999999999999999999e31",
            "-0." + "9"*90, "-0." + "9"*90 + "12",
        ]),
        (34, 6144, ["1e-70", "-1e-70", "1e6144", "-0.999", "1.5"]),
        (80, 6144, ["1e-100", "-1e-100", "0.125", "-0.125", "1234567"]),
    ]:
        ctx = d.Context(prec=p, Emin=1-emax, Emax=emax, clamp=1, traps=[])
        for x in values:
            vector(ctx, "log1p", d.Decimal(x))


if __name__ == "__main__":
    cases()
    shifted_cases()
