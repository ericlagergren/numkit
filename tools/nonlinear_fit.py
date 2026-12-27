"""Noisy geometric decay fit by eliminating the linear parameter, mpmath 1.3.0."""

from pathlib import Path

import mpmath as mp


def reference(dps):
    with mp.workdps(dps):
        y = [mp.mpf(v) / 100 for v in (250, 155, 89, 58, 33, 23)]

        def terms(b):
            u = sum(v * b**i for i, v in enumerate(y))
            v = sum(b**(2 * i) for i in range(len(y)))
            return u, v

        def stationarity(b):
            u, v = terms(b)
            du = sum(i * y[i] * b**(i - 1) for i in range(1, len(y)))
            dv = sum(2 * i * b**(2 * i - 1) for i in range(1, len(y)))
            return 2 * du * v - u * dv

        b = mp.findroot(stationarity, (mp.mpf("0.5"), mp.mpf("0.7")))
        u, v = terms(b)
        a = u / v
        r = [a * b**i - z for i, z in enumerate(y)]
        results = [a, b, sum(z*z for z in r), *r]
        return " ".join(mp.nstr(x, 80) for x in results)


if __name__ == "__main__":
    row = reference(120)
    if row != reference(200):
        raise ArithmeticError("unstable reference")
    Path("crates/numkit/tests/nonlinear_fit.txt").write_text(row + "\n")
