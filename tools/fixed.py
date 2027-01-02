"""Independent exact-rational model for the crate's fixed decimal policies."""
import random
from fractions import Fraction

rng = random.Random(1091)
max96 = 2**96 - 1


def operations(a, b):
    return (a+b, a-b, a*b, a/b if b else None, a-int(a/b)*b if b else None)


def fit(value):
    if value is None:
        return "zero_divisor"
    for scale in range(28, -1, -1):
        n = round(value * 10**scale)
        if abs(n) <= max96:
            return f"{n}e-{scale}"
    return "overflow"


for i in range(1000):
    for width in [32, 64, 96, 128, 256]:
        limit = 2**(width-1)
        for scale in [0, 2, 18, 40]:
            factor = 10**scale
            x = rng.randrange(-limit, limit)
            y = 0 if i == 0 else rng.randrange(-limit, limit)
            result = []
            for v in operations(Fraction(x, factor), Fraction(y, factor)):
                if v is None:
                    result.append("zero_divisor")
                    continue
                z = round(v*factor)
                result.append(z if -limit <= z < limit else "overflow")
            print(width, scale, x, y, *result)
    for _ in range(4):
        x = f"{rng.randint(-max96, max96)}e-{rng.randint(0, 28)}"
        y = f"{0 if i == 0 else rng.randint(-max96, max96)}e-{rng.randint(0, 28)}"
        print("net", 0, x, y, *(fit(v) for v in operations(Fraction(x), Fraction(y))))
