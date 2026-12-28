"""Direct DFT references.

python3 tools/fft.py > crates/numkit/tests/fft.txt
python3 tools/fft.py --bluestein > crates/numkit/tests/bluestein.txt
python3 tools/fft.py --real > crates/numkit/tests/real_fft.txt
"""
import argparse

from flint import acb, arb, ctx


def rounded(v):
    result = (v * 10**100 + arb("0.5")).floor().unique_fmpz()
    if result is None:
        raise ArithmeticError("ambiguous DFT reference")
    return f"{result}e-100"


def dft(n, inverse):
    samples = [acb(j * j % 11 - 5, j * 3 % 7 - 3) for j in range(n)]
    sign = 1 if inverse else -1
    for k in range(n):
        z = sum(x * acb(0, sign * 2 * arb.pi() * j * k / n).exp()
                for j, x in enumerate(samples))
        if inverse:
            z /= n
        print(rounded(z.real), rounded(z.imag))


def real_dft(n):
    print(n)
    for k in range(n // 2 + 1):
        z = sum((j * j % 11 - 5) * acb(0, -2 * arb.pi() * j * k / n).exp()
                for j in range(n))
        print(rounded(z.real), rounded(z.imag))

    # Independent Hermitian input. Each interior bin contributes twice
    # the real part of its rotation. The even Nyquist bin alternates sign.
    for j in range(n):
        y = arb(-3)
        for k in range(1, (n + 1) // 2):
            a, b = (2 * k + 1) % 9 - 4, k % 3 + 1
            phase = 2 * arb.pi() * j * k / n
            y += 2 * (a * phase.cos() - b * phase.sin())
        if n % 2 == 0:
            y += (-1)**j * ((n + 1) % 9 - 4)
        print(rounded(y / n))


ctx.dps = 140
parser = argparse.ArgumentParser(description=__doc__)
mode = parser.add_mutually_exclusive_group()
mode.add_argument("--bluestein", action="store_true")
mode.add_argument("--real", action="store_true")
args = parser.parse_args()
if args.real:
    for n in (1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 16, 17):
        real_dft(n)
elif args.bluestein:
    for n in (3, 5, 6, 9, 10, 11, 15, 17):
        for inverse in (False, True):
            print(n, "inverse" if inverse else "forward")
            dft(n, inverse)
else:
    dft(16, False)
