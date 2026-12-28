"""Generate directed MPFR hyperbolic bounds and check all libmpdec modes."""

import decimal as d

from transcendental import vector


def straddle(op, target):
    # Use the positive real inverse only to select adjacent inputs.
    # All checks use MPFR's forward function.
    with d.localcontext(prec=160):
        y = d.Decimal(target)
        if op == "tanh":
            x = ((1+y) / (1-y)).ln() / 2
        else:
            r = y*y + (1 if op == "sinh" else -1)
            x = (y + r.sqrt()).ln()
    with d.localcontext(prec=90):
        return x.next_minus(), x.next_plus()


def cases(op, p, emin, emax, values):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for s in values:
        x = d.Decimal(s)
        for t in (x, x.copy_negate()):
            print(emin, emax, end=" ")
            vector(ctx, op, t)


if __name__ == "__main__":
    for op in ("sinh", "cosh"):
        cases(op, 1, 0, 0, ["1e-12", "1", "2", "3", "6"])
        cases(op, 3, -2, 3, [
            *straddle(op, "1.245"), *straddle(op, "1.05"),
            *straddle(op, "9.995"), *straddle(op, "9995"),
            "0.1", "0.001", "6", "11",
        ])
        cases(op, 3, -20, 20, [
            "1e-20", "5e-23", "1.245e-24", "1.2450001e-24", "1.244999e-24",
        ])
        cases(op, 6, -1, 2, ["7", "8"])
        cases(op, 7, -95, 96, ["0.0625", "223", "224", "300"])
        cases(op, 34, -6143, 6144, ["1e-60", "1", "17.3125", "14148", "14155"])
        cases(op, 50, -50000, 50000, ["5e-25", "12345"])
    cases("sinh", 3, -2, 3, [*straddle("sinh", "0.01"), *straddle("sinh", "0.00005")])
    cases("cosh", 7, -95, 96, [*straddle("cosh", "1.0000005")])
    cases("tanh", 1, 0, 0, ["1e-12", *straddle("tanh", "0.5"), "1", "4.5", "50"])
    cases("tanh", 3, -2, 3, [
        *straddle("tanh", "0.1245"), *straddle("tanh", "0.9995"),
        *straddle("tanh", "0.01"), *straddle("tanh", "0.00005"),
        "0.1", "1", "7.49999", "7.5",
    ])
    cases("tanh", 3, -20, 20, [
        "1e-20", "5e-23", "1.245e-24", "1.2450001e-24", "1.244999e-24",
    ])
    cases("tanh", 7, -95, 96, ["0.0625", "13.5", "21", "160"])
    cases("tanh", 34, -6143, 6144, ["1e-60", "1", "17.3125", "53.99999", "54"])
    cases("tanh", 50, -50000, 50000, ["5e-25", "5", "75"])
