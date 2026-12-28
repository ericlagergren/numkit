"""Certify inverse Gaussian reference brackets using directed 2048-bit MPFR.

Run python3 -B tools/word_gaussian_inverse.py > crates/numkit/tests/word_gaussian_inverse.txt.
"""

import decimal as d

from normal import reference
from transcendental import DOWN, UP
from word_erf import endpoint as error
from word_normal import emit, endpoint as normal


def forward(op, y, side):
    """Bound the actual forward function at an exact decimal endpoint."""
    if op == "normal_inv":
        return normal("sf" if y < 0 else "cdf", str(y.copy_abs()), side)
    return error(op.removesuffix("_inv"), str(y), side)


def bracket(op, source):
    """The mpmath estimate only proposes candidates. Verify strict inequalities."""
    estimate = reference(op, source, 230)
    with d.localcontext(prec=180, Emin=-2_000_000, Emax=2_000_000):
        step = d.Decimal(1).scaleb(estimate.adjusted() - 119)
        low, high = estimate - step, estimate + step
    a, b = (high, low) if op == "erfc_inv" else (low, high)
    if not forward(op, a, UP) < d.Decimal(source) < forward(op, b, DOWN):
        raise ArithmeticError((op, source, a, b))
    return low, high


def cases(p, emax):
    ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
    tiny = f"1E{ctx.Etiny()}"
    one, half = d.Decimal(1), d.Decimal("0.5")
    below = str(ctx.next_minus(one))
    probes = {
        "normal_inv": [tiny, "1E-20", "0.01", "0.25", str(ctx.next_minus(half)),
                       str(ctx.next_plus(half)), "0.75", "0.99", below],
        "erf_inv": [tiny, "-" + tiny, f"1E{ctx.Emin}", "-0.1", "0.5",
                    "-0.5", "0.75", below, "-" + below],
        "erfc_inv": [tiny, "1E-20", "0.1", "0.5", below, str(ctx.next_plus(one)),
                     "1.5", "1.9", str(ctx.next_minus(d.Decimal(2)))],
    }
    for op, inputs in probes.items():
        for source in inputs:
            lo, hi = bracket(op, source)
            emit(ctx, op, source, lambda _op, _x, side: lo if side == DOWN else hi)


if __name__ == "__main__":
    for digits, upper in [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]:
        cases(digits, upper)
