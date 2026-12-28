"""Directed MPFR 4.2 sinc witnesses using exact dyadic inputs and libmpdec."""

import decimal as d

from half_turn import endpoint
from transcendental import DOWN, UP, finish, modes


def cases(p, emin, emax, inputs):
    ctx = d.Context(prec=p, Emin=emin, Emax=emax, clamp=1, traps=[])
    for x in map(d.Decimal, inputs):
        # Dyadic inputs are loaded exactly, then half_turn.endpoint
        # bounds numerator and denominator in opposite directions.
        lo, hi = (endpoint("sincpi", str(x), "-", side) for side in (DOWN, UP))
        fields = []
        for mode in modes:
            a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
            if a != b:
                raise ArithmeticError((x, mode, a, b))
            fields.append(a)
        print(emin, emax, p, x, *fields)


if __name__ == "__main__":
    cases(1, 0, 0, ["0.125", "0.5", "1.5", "2.5", "4.875"])
    with d.localcontext(prec=900):
        h = d.Decimal(2) ** -128
        cases(3, -2, 2, [
            "0.875", "10.5", "12.25", "31.125", "9999.75", 1-h, 1+h,
        ])
        cases(16, -383, 384, [
            *(d.Decimal(k) + s * h for k in range(1, 6) for s in (-1, 1)),
            h, h / 2, "1.25", "3.75", "3.0625", "3.9375",
        ])
        cases(56, -6143, 6144, [
            h / 4, d.Decimal(2) ** -200,
            *(d.Decimal(10) ** 180 + s * h for s in (-1, 1)),
            *(d.Decimal(10) ** 200 + d.Decimal(x) for x in ("0.5", "0.125", "0.75")),
        ])
