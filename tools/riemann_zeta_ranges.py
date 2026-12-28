"""Regenerate measured zeta windows using python-flint 0.9."""

from flint import arb, ctx


WINDOWS = [
    ("0", "0.125"),
    ("1e-70", "0.75"),
    ("0.125", "0.5"),
    ("0.5", "0.9999"),
    ("0.9", "0." + "9" * 90),
    ("1." + "0" * 89 + "1", "1.25"),
    ("1.25", "2"),
    ("2", "16"),
    ("16", "128"),
]


def window(left, right):
    a, b = arb(left), arb(right)
    assert a < b and (b < 1 or a > 1)
    # Include interior points as an independent check of the ordering.
    scale = 10**160
    low = b.zeta() * scale
    high = a.zeta() * scale
    for k in range(1, 8):
        y = (a + (b - a) * k / 8).zeta() * scale
        assert low < y < high
    lo = int(low.lower().floor().unique_fmpz())
    hi = int(high.upper().ceil().unique_fmpz())
    return f"{lo}e-160", f"{hi}e-160"


if __name__ == "__main__":
    ctx.dps = 440
    for a, b in WINDOWS:
        print(a, b, *window(a, b))
