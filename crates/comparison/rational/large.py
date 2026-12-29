"""Optional crossover sweep. Use one family per run to bound time and space."""
from argparse import ArgumentParser
from math import gcd
from random import Random
import sys

sys.set_int_max_str_digits(0)


def fibonacci(n):
    if not n:
        return 0, 1
    a, b = fibonacci(n // 2)
    x, y = a * (2*b-a), a*a+b*b
    return (y, x+y) if n % 2 else (x, y)


def operands(k, family):
    rng = Random(917203 + k)

    def word(n):
        return (1 << (n-1)) | rng.getrandbits(n-1)

    if family == "fibonacci":
        # Consecutive pairs have almost exclusively unit quotients.
        a, b = fibonacci(int(k / 0.69424191363))
    for i in range(32):
        if family == "fibonacci":
            a, b = b, a+b
            yield b, a
        elif family == "shared":
            d = word(k//4)
            yield word(k-k//4)*d, word(k-k//4)*d
        elif family == "unequal":
            yield word(k), word(k//3)
        elif family == "quotients":
            # Long runs of small quotients interrupted by a large one.
            a, b = word(64), word(63)
            while a.bit_length() < k:
                q = 1 if rng.randrange(32) else word(64)
                a, b = q*a+b, a
            yield a, b
        else:
            yield word(k), word(k)


parser = ArgumentParser(description=__doc__)
parser.add_argument("family", choices=["random", "shared", "unequal", "fibonacci", "quotients"])
parser.add_argument("bits", nargs="*", type=int, default=[32768,65536,131072,262144,524288])
args = parser.parse_args()
for k in args.bits:
    for a, b in operands(k, args.family):
        print("gcd-"+args.family,k,a,b,gcd(a,b),sep="\t")
