"""Regenerate crates/numkit/tests/real/pfq.txt with python-flint 0.9 and mpmath 1.3."""

from math import factorial

from flint import arb, ctx
import mpmath as mp

ctx.dps = 550
mp.mp.dps = 550
SCALE = 290

# Verify the uniform estimates in docs/real/PFQ.md using only integers.
last = 9 * (256 + 32 + 170)
assert 8 * 3 * 400**4 < 7 * 4 * 385**4
assert 10 * 3**9 < 4**9
assert (last + 15)**60 < 10**169 * factorial(15)**4
assert (last + 15)**5 < 2**63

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
    ([5, 4, 3, 2], [11, 8, 6], "0.251"),
    ([5, 4, 3, 2], [11, 8, 6], "-0.251"),
    ([16] * 4, [1] * 3, "0.75"),
    ([16] * 4, [1] * 3, "-0.75"),
    ([1, 1, 1], [2, 2], "0.75"),
    ([1, 1, 1], [2, 2], "-0.75"),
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
