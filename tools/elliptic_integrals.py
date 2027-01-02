"""Complete elliptic integrals in the parameter convention, mpmath 1.3.0.

python3 tools/elliptic_integrals.py > crates/numkit/tests/elliptic_integrals.txt
"""

import mpmath as mp


def evaluate(s, precision):
    with mp.workdps(precision):
        m = mp.mpf(s)
        return [mp.nstr(f(m), 150) for f in (mp.ellipk, mp.ellipe)]


for parameter in [
    "-3.21e2000", "-1e100", "-12345.67", "-9", "-1.125", "-1", "-0.125",
    "-1e-90", "0", "1e-90", "0.2", "0.5", "0.8125", "0.98",
    "0.9999999", "0." + "9"*50, "0." + "9"*100,
]:
    values = evaluate(parameter, 290)
    if values != evaluate(parameter, 370):
        raise ArithmeticError(parameter)
    print(parameter, *values)
