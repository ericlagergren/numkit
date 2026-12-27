"""Direct DFT reference. Run python3 tools/fft.py > crates/numkit/tests/fft.txt."""
from flint import acb, arb, ctx

ctx.dps = 140
n = 16
samples = [acb(j * j % 11 - 5, j * 3 % 7 - 3) for j in range(n)]
for k in range(n):
    z = sum(x * acb(0, -2 * arb.pi() * j * k / n).exp()
            for j, x in enumerate(samples))
    parts = []
    for v in (z.real, z.imag):
        rounded = (v * 10**100 + arb("0.5")).floor().unique_fmpz()
        if rounded is None:
            raise ArithmeticError("ambiguous DFT reference")
        parts.append(f"{rounded}e-100")
    print(*parts)
