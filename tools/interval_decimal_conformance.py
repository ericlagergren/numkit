"""Scalar MPFR bounds for the binary64 interval examples.

Keep interval topology, decorations and the selection of extrema in the Rust
tests. Only the images of exact dyadic points need a numerical reference.
"""

import decimal as d
import math

from interval_inverse import bounds


def points():
    for op in ("sin", "cos", "tan"):
        for x in (math.pi / 2, math.pi):
            yield op, x
            yield op, math.nextafter(x, math.inf)
    yield "tan", 2.0**-51
    for sign in (-1, 1):
        for op in ("asin", "acos"):
            yield op, sign * math.nextafter(1.0, 0.0)
            yield op, sign * 1.0
        yield "atan2/-1", sign * 0.0
        yield "atan2/-1", sign * 1.0


def project(x, upper):
    y = float(x)
    if upper and y < x:
        return math.nextafter(y, math.inf)
    if not upper and y > x:
        return math.nextafter(y, -math.inf)
    return y


if __name__ == "__main__":
    for op, x in points():
        # Decimal.from_float preserves the exact input, including signed zero.
        lo, hi = bounds(op, str(d.Decimal.from_float(x)))
        fields = []
        for upper, mode in enumerate((d.ROUND_FLOOR, d.ROUND_CEILING)):
            edge = hi if upper else lo
            ref = d.Context(prec=80, rounding=mode).create_decimal(edge)
            y = project(ref, upper)
            if project(lo, upper) != y or project(hi, upper) != y:
                raise ArithmeticError((op, x, mode))
            fields.extend((ref if ref else 0, y))
        print(op, x, *fields)
