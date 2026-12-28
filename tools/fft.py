"""Direct DFT references.

python3 tools/fft.py > crates/numkit/tests/fft.txt
python3 tools/fft.py --bluestein > crates/numkit/tests/bluestein.txt
"""
import argparse

from flint import acb, arb, ctx


def dft(n, inverse):
    samples = [acb(j * j % 11 - 5, j * 3 % 7 - 3) for j in range(n)]
    sign = 1 if inverse else -1
    for k in range(n):
        z = sum(x * acb(0, sign * 2 * arb.pi() * j * k / n).exp()
                for j, x in enumerate(samples))
        if inverse:
            z /= n
        parts = []
        for v in (z.real, z.imag):
            rounded = (v * 10**100 + arb("0.5")).floor().unique_fmpz()
            if rounded is None:
                raise ArithmeticError("ambiguous DFT reference")
            parts.append(f"{rounded}e-100")
        print(*parts)


ctx.dps = 140
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--bluestein", action="store_true")
if parser.parse_args().bluestein:
    for n in (3, 5, 6, 9, 10, 11, 15, 17):
        for inverse in (False, True):
            print(n, "inverse" if inverse else "forward")
            dft(n, inverse)
else:
    dft(16, False)
