"""Sample real integer-order Y and K windows with python-flint 0.9."""

from flint import arb, ctx


WINDOWS = [
    (0, "0.89357696627916752158488710205833824", "0.89357696627916752158488710205833825", 16),
    (0, "1.875", "2.625", 32),
    (0, "10", "64", 256),
    (-1, "1.5", "2.75", 32),
    (1, "0.125", "6.5", 64),
    (2, "1e-20", "1e-12", 16),
    (-7, "7.5", "15", 64),
    (13, "7", "31.5", 128),
    (64, "63.5", "64", 32),
]


def bounds(values):
    scaled = [x * 10**118 for x in values]
    lo = min(int(x.lower().floor().unique_fmpz()) for x in scaled)
    hi = max(int(x.upper().ceil().unique_fmpz()) for x in scaled)
    return f"{lo}e-118", f"{hi}e-118"


if __name__ == "__main__":
    ctx.dps = 240
    for n, a, b, count in WINDOWS:
        xs = [((count - i) * arb(a) + i * arb(b)) / count for i in range(count + 1)]
        y = [x.bessel_y(n) for x in xs]
        k = [x.bessel_k(n) for x in xs]
        if a == "1.875":
            assert max(y) > y[0] and max(y) > y[-1]
        if a == "10":
            assert min(y) < min(y[0], y[-1]) and max(y) > max(y[0], y[-1])
        assert all(left > right for left, right in zip(k, k[1:]))
        print(n, a, b, *bounds(y), *bounds(k))
