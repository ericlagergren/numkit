"""Regenerate the complex decimal cut and nonfinite examples.

Requires gmpy2 2.3.2 with GNU MPC 1.4.1 and MPFR 4.2.2.
python3 tools/complex_decimal_mpc.py > crates/numkit/tests/complex_decimal_mpc.txt
"""

from itertools import product

import gmpy2 as g


def cases():
    # All inputs are dyadic. Approach each side exactly and from off-axis.
    tiny = "0.0000000000009094947017729282379150390625"  # 2^-40
    zeros = ("0", "-0")
    offsets = (*zeros, tiny, "-" + tiny)
    for name in ("sin", "cos", "tan", "sinh", "cosh", "tanh"):
        for x, y in product(zeros, (*zeros, "2", "-2")):
            yield name, x, y
            if y not in zeros:
                yield name, y, x
    for name in ("asin", "acos", "atanh", "acosh", "asinh", "atan"):
        for x, y in product(("2", "-2", "1", "-1", "0.5", "-0.5"), offsets):
            if name in ("asinh", "atan"):
                yield name, y, x
            else:
                yield name, x, y
    for y, (p, q) in product(offsets, (("0.5", "0"), ("-0.25", "-0"), ("0.25", "-0.5"))):
        yield "pow", "-4", y, p, q
    for y, q in product(zeros, ("1", "-1")):
        yield "pow", "-1", y, "0", q
    for x, y in product(zeros, repeat=2):
        for p, q in (("0.5", "0"), ("0", "0"), ("-0.5", "0"), ("1", "1")):
            yield "pow", x, y, p, q

    # MPC accepts nonfinite arguments. Record both components, even when
    # the finite-input numkit API rejects the call before evaluation.
    for special in ("Infinity", "-Infinity", "NaN"):
        for x, y in ((special, "-0"), ("0", special), (special, "1"), ("-1", special)):
            for name in ("sin", "cos", "tan", "sinh", "cosh", "tanh",
                         "asin", "acos", "asinh", "acosh", "atan", "atanh"):
                yield name, x, y
            yield "pow", x, y, "0.5", "0"
            yield "pow", "-1", "-0", x, y


def component(x):
    if g.is_nan(x):
        return "NaN"
    if g.is_infinite(x):
        return "-Infinity" if x < 0 else "Infinity"
    if x == 0:
        return "-0" if x.is_signed() else "0"
    return format(x, ".65g")


def reference(bits, name, x, y, *exponent):
    with g.context(precision=bits):
        z = g.mpc(g.mpfr(x), g.mpfr(y))
        if name == "pow":
            p, q = exponent
            result = z ** g.mpc(g.mpfr(p), g.mpfr(q))
        else:
            result = getattr(g, name)(z)
        return component(result.real), component(result.imag)


for case in cases():
    result = reference(512, *case)
    if result != reference(768, *case):
        raise ArithmeticError(case)
    print(*case, *result)
