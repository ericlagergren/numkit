"""Binary polar and exact square root fixtures, gmpy2 2.3.2 / MPC 1.4.1 / MPFR 4.2.2.

python3 -B tools/binary_mpc.py > crates/numkit/tests/binary_mpc.txt
"""

from itertools import product

import gmpy2 as g

from binary_mpfr import MODES, text


def cases():
    zeros = ("0", "-0")
    signs = ("1", "-1")
    for x, y in product((*zeros, *signs, "inf", "-inf"), repeat=2):
        yield x, y, x in (*zeros, *signs) and y in zeros
    for x, y in product(("4", "-4"), zeros):
        yield x, y, True
    for x, y in product(("3", "-3"), ("4", "-4")):
        yield x, y, True
    for large, sign in product(signs, repeat=2):
        tiny = g.mul_2exp(g.mpfr(sign), -80)
        yield large, tiny, False
        yield tiny, large, False


def reference(cx, op, a, b):
    cx.clear_flags()
    value = op(a, b)
    if cx.invalid or cx.divzero or cx.overflow or cx.underflow:
        raise ArithmeticError((op, a, b))
    return f"{text(value)}:{'i' if cx.inexact else '-'}"


def row(bits, real, imag, exact_root):
    with g.context(precision=bits, round=g.RoundToNearest) as cx:
        x, y = g.mpfr(real), g.mpfr(imag)
        z = g.mpc(x, y)
        # The public Complex<Float> methods use nearest-even at 53 bits.
        # Compare signed encodings, including all four signed origins.
        if text(g.phase(z)) != text(g.atan2(y, x)) or text(abs(z)) != text(g.hypot(x, y)):
            raise ArithmeticError((bits, x, y))
        root = ("-", "-")
        if bits == 53 and exact_root:
            cx.clear_flags()
            w = g.sqrt(z)
            if cx.inexact:
                raise ArithmeticError(z)
            root = text(w.real), text(w.imag)
        results = []
        for mode in MODES:
            cx.round = mode
            results.append(reference(cx, g.atan2, y, x))
            results.append(reference(cx, g.hypot, x, y))
        print(bits, text(x), text(y), *root, *results)


if __name__ == "__main__":
    for precision in (24, 53, 113):
        for case in cases():
            row(precision, *case)
