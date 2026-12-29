"""Isolate Bessel J zeros with mpmath 1.3 and python-flint 0.9."""

from flint import arb, ctx
from mpmath import mp


def sign(n, x):
    y = x.bessel_j(n)
    assert y > 0 or y < 0
    return 1 if y > 0 else -1


def generate():
    # Consecutive zeros on [1,64] are more than two units apart.
    # Count them from the Arb endpoint signs independently of mpmath.
    # Scan all cells, including the initial cells skipped by the Rust
    # search and the first orders beyond its supported indices.
    total = 0
    for n in range(65):
        a, previous, k = 1, sign(n, arb(1)), 0
        assert previous == 1
        for b in [*range(3, 64, 2), 64]:
            current = sign(n, arb(b))
            if current != previous:
                k += 1
                root = mp.besseljzero(n, k)
                lo = int(mp.floor(root * 10**60))
                hi = lo + 1
                x, y = arb(lo) / 10**60, arb(hi) / 10**60
                assert a < x < y < b
                assert sign(n, x) == previous and sign(n, y) == current
                print(n, k, f"{lo}e-60", f"{hi}e-60")
            a, previous = b, current
        assert (k > 0) == (n <= 56)
        total += k
    assert total == 506


if __name__ == "__main__":
    mp.dps = 100
    ctx.dps = 160
    generate()
