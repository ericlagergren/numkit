"""Independent real zeta references with mpmath 1.3.0.

python3 tools/riemann_zeta.py > crates/numkit/tests/riemann_zeta.txt
"""

import mpmath as mp


def evaluate(s, precision):
    with mp.workdps(precision):
        return mp.nstr(mp.zeta(mp.mpf(s)), 280 if s == "-1025" else 175)


for argument in [
    "-400000003", "-400000001", "-1027", "-1025", "-1.5", "-0.5", "-1e-12",
    "-127." + "9" * 128, "-128." + "0" * 127 + "1",
    "-1", "-3", "-13", "-99", "1e-70", "0.01", "0.125", "0.5", "0.88",
    "0.99", "0." + "9" * 45, "0." + "9" * 90,
    "1." + "0" * 89 + "1", "1." + "0" * 44 + "1", "1.01", "1.5",
    "2", "3", "4", "7.25", "11.5", "24", "63.99", "100", "300",
]:
    result = evaluate(argument, 360)
    if result != evaluate(argument, 450):
        raise ArithmeticError("insufficient precision")
    print(argument, result)
