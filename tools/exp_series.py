"""Check the exp_series probe's --values stream against python-flint 0.9."""

import sys

from flint import arb, ctx


def verify(lines):
    expected = [16, 64, 256, 1024, 4096, 16384]
    for digits, row in zip(expected, lines, strict=True):
        precision, lower, upper, rounded = row.split()
        if int(precision) != digits:
            raise ValueError(f"unexpected precision {precision}")
        ctx.dps = digits + 40
        exact = arb(1).exp()
        if not arb(lower) < exact < arb(upper):
            raise ArithmeticError(f"enclosure missed at {digits} digits")
        # e is between 2 and 3. Rule out halfway cases on either side.
        if not abs(arb(rounded) - exact) < arb(f"5e-{digits}"):
            raise ArithmeticError(f"rounding missed at {digits} digits")
        print(f"verified {digits} digits")


if __name__ == "__main__":
    verify(sys.stdin)
