"""GNU MPC reference values for both inverse tangents via gmpy2 2.3.2.

python3 tools/complex_decimal_tangents.py > crates/numkit/tests/complex_decimal_tangents.txt
"""

from decimal import Decimal, ROUND_05UP, localcontext

import gmpy2 as g


def values(x, y, bits):
    with g.context(precision=bits):
        z = g.mpc(g.mpfr(x), g.mpfr(y))
        a, b = g.atanh(z), g.atan(z)
        # Keep the side of each decimal rounding boundary for shorter
        # directed results, even for relative corrections of order 10^-400.
        with localcontext() as c:
            c.prec = 100
            c.rounding = ROUND_05UP
            return [str(+Decimal(format(v, ".600e"))) if v else str(v)
                    for v in (a.real, a.imag, b.real, b.imag)]


for x, y in [
    ("0.125", "0.25"), ("0.6", "0.8"), ("2", "-3"), ("-7.25", "0.4"),
    ("1", "0.01"), ("1", "-1e-120"), ("0.0001", "1"), ("-1e-120", "-1"),
    ("1.000000000000000000000000000001", "1e-30"),
    ("1e-30", "-0.999999999999999999999999999999"),
    ("2", "0"), ("2", "-0"), ("-2", "0"), ("-2", "-0"),
    ("0", "2"), ("-0", "2"), ("0", "-2"), ("-0", "-2"),
    ("0.25", "-0"), ("-0", "-0.25"), ("1e-90", "-3.75"),
    ("-4.5", "1e-90"), ("2e200", "-3e200"), ("-7e-3", "3e140"),
]:
    components = values(x, y, 3072)
    if components != values(x, y, 4096):
        raise ArithmeticError((x, y))
    print(x, y, *components)
