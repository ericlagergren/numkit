"""Strict negative Airy root brackets from python-flint 0.9."""

from flint import arb, ctx


def sign(y):
    assert y > 0 or y < 0
    return 1 if y > 0 else -1


def generate():
    scale = arb(10)**60
    for name, value, root, total in [
        ("Ai", arb.airy_ai, arb.airy_ai_zero, 38),
        ("Bi", arb.airy_bi, arb.airy_bi_zero, 39),
    ]:
        hi, previous, k = arb(0), sign(value(arb(0))), 0
        assert previous == 1
        for step in range(1, 65):
            lo = -arb(step) / 2
            current = sign(value(lo))
            if current != previous:
                k += 1
                z = root(k) * scale
                a = int(z.lower().floor().unique_fmpz())
                b = int(z.upper().ceil().unique_fmpz())
                assert b == a + 1 and a < z < b
                x, y = arb(a) / scale, arb(b) / scale
                assert lo < x < y < hi
                assert sign(value(x)) == current and sign(value(y)) == previous
                if k <= 32:
                    print(name, k, f"{a}e-60", f"{b}e-60")
            hi, previous = lo, current
        assert k == total


if __name__ == "__main__":
    ctx.dps = 160
    generate()
