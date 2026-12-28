"""Independent Acb samples in boxes of amplitude, parameter and characteristic."""

from itertools import product

from flint import acb, ctx


BOXES = [
    ("0.05", "0.25", "-0.875", "0.6", "-0.75", "0.25"),
    ("-0.75", "-0.25", "-0.875", "0.6", "-0.75", "0.25"),
    ("-0.125", "0.5", "-0.875", "0.6", "-0.75", "0.25"),
    ("-1", "0.875", "-1", "1", "-1", "1"),
    ("-0.8", "-0.4", "0.375", "1", "-1", "-0.9375"),
    ("0.375", "1", "-1", "-0.125", "0.875", "1"),
    ("-1e-40", "2e-40", "-0.875", "-0.5", "0.125", "0.25"),
]


def axis(a, b):
    lo, hi = acb(a), acb(b)
    return lo, (lo + hi) / 2, hi


def bounds(box):
    samples = [[], [], []]
    for phi, m, n in product(axis(*box[:2]), axis(*box[2:4]), axis(*box[4:])):
        values = (
            acb.elliptic_f(phi, m),
            acb.elliptic_e_inc(phi, m),
            acb.elliptic_pi_inc(n, phi, m),
        )
        for points, y in zip(samples, values):
            assert y.is_finite() and y.imag.contains(0)
            points.append(y.real * 10**240)
    for points in samples:
        lo = min(int(y.lower().floor().unique_fmpz()) for y in points)
        hi = max(int(y.upper().ceil().unique_fmpz()) for y in points)
        yield f"{lo}e-240"
        yield f"{hi}e-240"


if __name__ == "__main__":
    ctx.dps = 380
    for window in BOXES:
        print(*window, *bounds(window))
