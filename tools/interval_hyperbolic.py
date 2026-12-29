"""Directed MPFR point bounds for real sets, intervals and balls."""

import decimal as d

from interval_inverse import bounds


if __name__ == "__main__":
    down = d.Context(prec=80, rounding=d.ROUND_FLOOR).create_decimal
    up = d.Context(prec=80, rounding=d.ROUND_CEILING).create_decimal
    # Exact dyadics on both sides of the first halving and the decimal
    # p=16 saturation shortcut. The smallest also exercises the tiny path.
    for x in (2.0**-80, 0.5 - 2.0**-10, 0.5, 0.5 + 2.0**-10,
              2.0, 35.875, 36.0, 36.125):
        value = str(d.Decimal.from_float(x))
        for op in ("sinh", "cosh", "tanh"):
            lo, hi = bounds(op, value)
            print(op, value, down(lo), up(hi))
