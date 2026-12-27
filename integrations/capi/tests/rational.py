"""Differential tests for the C fractions using Python's exact Fraction."""

import ctypes as C
from fractions import Fraction
from operator import add, mul, sub, truediv
import random
import sys


lib = C.CDLL(sys.argv[1])
rng = random.Random(595)
ops = {
    "add": add, "sub": sub, "mul": mul, "div": truediv,
    # Remainder uses truncation toward zero, unlike Python's %.
    "rem": lambda a, b: a - int(a / b) * b,
}


def bind(name, result, *args):
    f = getattr(lib, "numkit_" + name)
    f.argtypes = args
    f.restype = result
    return f


def check(condition, *details):
    if not condition:
        raise AssertionError(details)


def cases(bits):
    half = 1 << (bits - 1)
    limit = half * 2 - 1
    yield Fraction(-half), Fraction(-1)
    yield Fraction(half - 1, limit), Fraction(half - 1, limit)
    yield Fraction(-half, limit), Fraction(-half, limit)
    # Every width is even, so 3 divides limit and the sum cancels.
    yield Fraction(1, limit), Fraction(2, limit)
    for size in (8, bits // 2, bits):
        def value():
            n = rng.randrange(-(1 << (size - 1)), 1 << (size - 1))
            return Fraction(n, rng.randrange(1, 1 << size))

        for _ in range(40):
            x, y = value(), value()
            yield x, y or Fraction(1)


def bounded(bits):
    prefix = f"rational{bits}_"
    if bits <= 64:
        signed = getattr(C, f"c_int{bits}")
        unsigned = getattr(C, f"c_uint{bits}")
    else:
        signed = unsigned = C.c_uint64 * (bits // 64)

    class Word(C.Structure):
        _fields_ = [("n", signed), ("d", unsigned)]

    class Result(C.Structure):
        _fields_ = [("value", Word), ("error", C.c_int32)]

    def limbs(n):
        if bits <= 64:
            return n
        return unsigned(*(n >> shift for shift in range(0, bits, 64)))

    def word(x):
        return Word(limbs(x.numerator), limbs(x.denominator))

    compare = bind(prefix + "compare", C.c_int32, Word, Word)
    functions = {op: bind(prefix + op, Result, Word, Word) for op in ops}
    count = 0
    for x, y in cases(bits):
        check(compare(word(x), word(y)) == (x > y) - (x < y), bits, x, y)
        for op, fn in functions.items():
            z = ops[op](x, y)
            r = fn(word(x), word(y))
            fits = (-(1 << (bits - 1)) <= z.numerator < 1 << (bits - 1)
                    and z.denominator < 1 << bits)
            # Both components fill whole words. Compare every limb of
            # the reduced value, including the upper sign bits.
            check(r.error == (0 if fits else 1), bits, x, op, y, z, r.error)
            if fits:
                check(bytes(r.value) == bytes(word(z)), bits, x, op, y, z)
            count += 1
    print(f"rational{bits}: {count} exact arithmetic checks passed")


def arbitrary():
    class Result(C.Structure):
        _fields_ = [("value", C.c_void_p), ("error", C.c_int32)]

    parse = bind("rational_parse", Result, C.c_char_p, C.c_size_t)
    render = bind("rational_format", C.c_size_t, C.c_void_p, C.c_char_p, C.c_size_t)
    release = bind("rational_free", None, C.c_void_p)
    functions = {op: bind("rational_" + op, Result, C.c_void_p, C.c_void_p) for op in ops}

    def read(x):
        s = str(x).encode("ascii")
        r = parse(s, len(s))
        check(not r.error and r.value, x, r.error)
        return r.value

    count = 0
    for x, y in cases(512):
        a, b = read(x), read(y)
        try:
            for op, fn in functions.items():
                z = ops[op](x, y)
                r = fn(a, b)
                check(not r.error and r.value, x, op, y, r.error)
                try:
                    size = render(r.value, None, 0)
                    buf = C.create_string_buffer(size + 1)
                    check(render(r.value, buf, size + 1) == size, size)
                    check(buf.value.decode("ascii") == f"{z.numerator}/{z.denominator}",
                          x, op, y, buf.value)
                finally:
                    release(r.value)
                count += 1
        finally:
            release(b)
            release(a)
    print(f"rational: {count} exact arithmetic checks passed")


for width in (32, 64, 128, 256):
    bounded(width)
arbitrary()
