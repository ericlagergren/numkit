"""Regenerate crates/numkit/tests/real/pfq.txt with python-flint 0.9 and mpmath 1.3."""

from flint import arb, ctx
import mpmath as mp

ctx.dps = 550
mp.mp.dps = 550
SCALE = 290

CASES = [
    ([], [], "16"),
    ([], [], "-16"),
    ([], [1, 2, 3, 4], "16"),
    ([], [1, 2, 3, 4], "-16"),
    ([2, 7], [1, 3, 9], "5.25"),
    ([2, 7], [1, 3, 9], "-5.25"),
    ([16] * 4, [1] * 4, "16"),
    ([16] * 4, [1] * 4, "-16"),
    ([16] * 4, [1] * 3, "0.25"),
    ([16] * 4, [1] * 3, "-0.25"),
    ([1, 1, 1], [2, 2], "0.25"),
    ([1, 1, 1], [2, 2], "-0.25"),
    ([1, 2, 3], [4, 5, 6, 7], "1e-100"),
    ([1, 2, 3], [4, 5, 6, 7], "-1e-100"),
    ([5, 4, 3, 2], [11, 8, 6], "0.249"),
    ([5, 4, 3, 2], [11, 8, 6], "-0.249"),
]


def params(values):
    return ",".join(map(str, values)) or "-"


for top, bottom, arg in CASES:
    # Floor and ceil the directed Arb endpoints to a fixed decimal grid.
    # mpmath cross-checks the same interval independently. A value exactly
    # on a grid line may require the two adjacent cells.
    value = arb(arg).hypgeom(top, bottom) * 10**SCALE
    assert value.is_finite()
    lo = int(value.lower().floor().unique_fmpz())
    hi = int(value.upper().ceil().unique_fmpz())
    witness = mp.hyper(top, bottom, mp.mpf(arg)) * 10**SCALE
    assert hi - lo in (1, 2) and lo < witness < hi
    print(params(top), params(bottom), arg, f"{lo}e-{SCALE}", f"{hi}e-{SCALE}")
