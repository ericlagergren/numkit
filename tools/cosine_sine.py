"""Independent DCT-II and DST-II sums and normalized type-III inverses.

python3 -B tools/cosine_sine.py > crates/numkit/tests/cosine_sine.txt
"""

from flint import arb, ctx


def direct(n, sine, inverse):
    samples = [j*j % 13 - 5 + j % 3 for j in range(n)]
    trig = arb.sin if sine else arb.cos
    for k in range(n):
        z = arb(0)
        for j, sample in enumerate(samples):
            time, frequency = (k, j) if inverse else (j, k)
            phase = (2*time + 1) * (frequency + int(sine))
            term = sample * trig(arb.pi() * phase / (2*n))
            if inverse and j == (n - 1 if sine else 0):
                term /= 2
            z += term
        z = z/n if inverse else 2*z
        rounded = (z * 10**100 + arb("0.5")).floor().unique_fmpz()
        if rounded is None:
            raise ArithmeticError("ambiguous transform reference")
        print(f"{rounded}e-100")


if __name__ == "__main__":
    ctx.dps = 140
    for n in (1, 2, 3, 4, 5, 8, 9, 10, 17):
        for sine in (False, True):
            for inverse in (False, True):
                print(n, "dst" if sine else "dct", "inverse" if inverse else "forward")
                direct(n, sine, inverse)
