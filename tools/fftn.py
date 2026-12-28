"""Generate direct multidimensional DFT references with python-flint.

python3 -B tools/fftn.py > crates/numkit/tests/fftn.txt
"""

from fractions import Fraction
from itertools import product

from flint import acb, arb, ctx


def direct(shape, inverse):
    """Sum single exponentials over all input coordinates for each bin."""
    indices = list(product(*(range(n) for n in shape)))
    samples = [acb(j*j % 11 - 5, j*3 % 7 - 3) for j in range(len(indices))]
    sign = 1 if inverse else -1
    for k in indices:
        value = acb(0)
        for j, z in zip(indices, samples, strict=True):
            phase = sum(Fraction(a*b, n) for a, b, n in zip(j, k, shape, strict=True))
            angle = sign * 2 * arb.pi() * phase.numerator / phase.denominator
            value += z * acb(0, angle).exp()
        if inverse:
            value /= len(indices)
        parts = []
        for v in (value.real, value.imag):
            rounded = (v * 10**100 + arb("0.5")).floor().unique_fmpz()
            if rounded is None:
                raise ArithmeticError("ambiguous multidimensional reference")
            parts.append(f"{rounded}e-100")
        print(*parts)


if __name__ == "__main__":
    ctx.dps = 140
    for shape in ((2, 3, 5), (3, 5, 2), (3, 4), (2, 1, 3, 2)):
        for inverse in (False, True):
            print(*shape, "inverse" if inverse else "forward")
            direct(shape, inverse)
