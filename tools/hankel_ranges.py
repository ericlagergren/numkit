"""Cartesian samples from complex K with python-flint 0.9."""

from flint import arb, ctx

from hankel import hankel


WINDOWS = [
    (0, "0.1", "1", 16),
    (-1, "1e-20", "1e-12", 16),
    (-3, "0.25", "1", 16),
    (0, "1.875", "2.625", 32),
    (0, "10", "64", 128),
    (1, "0.125", "6.5", 32),
    (-7, "7.5", "15", 32),
    (13, "7", "31.5", 32),
    (64, "63.5", "64", 16),
]


def bounds(values):
    scaled = [x * 10**118 for x in values]
    lo = min(int(x.lower().floor().unique_fmpz()) for x in scaled)
    hi = max(int(x.upper().ceil().unique_fmpz()) for x in scaled)
    return f"{lo}e-118", f"{hi}e-118"


if __name__ == "__main__":
    ctx.dps = 250
    for n, a, b, count in WINDOWS:
        samples = []
        for i in range(count + 1):
            x = ((count - i) * arb(a) + i * arb(b)) / count
            first = hankel(n, x, -1)
            second = hankel(n, x, 1)
            assert first.overlaps(second.conjugate())
            samples.append((first, second))
        real = bounds(r.real.union(s.real) for r, s in samples)
        imag = bounds(r.imag.union(-s.imag) for r, s in samples)
        print(n, a, b, *real, *imag)
