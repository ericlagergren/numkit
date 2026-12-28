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
    for n in range(9):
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
                if k <= 16:
                    print(n, k, f"{lo}e-60", f"{hi}e-60")
            a, previous = b, current
        assert k == 20 - n // 2


if __name__ == "__main__":
    mp.dps = 100
    ctx.dps = 160
    generate()
