"""Regenerate normal.txt using mpmath 1.3 and Python libmpdec."""

import decimal as d

import mpmath as mp

from transcendental import finish, modes


def reference(op, value, precision):
    with mp.workdps(precision):
        x = mp.mpf(value)
        root = mp.sqrt(2)
        if op == "normal_cdf":
            y = mp.erfc(-x / root) / 2
        elif op == "erf_inv":
            y = mp.erfinv(x)
        elif x < mp.mpf("1e-120"):
            # The central formula would subtract a probability with
            # millions of leading zeros from one. Solve by secant instead.
            p = 2*x if op == "normal_inv" else x
            seed = mp.sqrt(-mp.log(p))
            z = mp.findroot(lambda a: mp.log(mp.erfc(a)) - mp.log(p), (seed, seed - 1))
            y = -root*z if op == "normal_inv" else z
        elif op == "normal_inv":
            y = root * mp.erfinv(2*x - 1)
        else:
            y = mp.erfinv(1 - x)
        return d.Decimal(mp.nstr(y, 150))


def cases():
    tiny = "1e-100000000000000000"
    near = "0." + "9" * 80
    mid = "0.5" + "0" * 78 + "1"
    yield 5, 2, "normal_cdf", ["-6", "-4", "-2", "0.125", "4", "12"]
    yield 5, 2, "normal_inv", ["0.499999999", "0.501", tiny]
    yield 5, 2, "erf_inv", ["-1e-10", "-0.05", "0.1"]
    yield 5, 2, "erfc_inv", ["1.0000000001", "0.95", tiny]
    yield 16, 384, "normal_cdf", ["-100", "-20", "-12", "-10", "-1", "-1e-70",
                                 "1e-70", "1", "10", "20"]
    yield 16, 384, "normal_inv", [tiny, "1e-100000", "1e-100", "0.01", "0.25",
                                 "0.4", "0.6", mid, "0.75", "0.98", near]
    yield 16, 384, "erf_inv", ["-0.99", "-0.5", "-1e-90", "0.25", "0.8", near]
    yield 16, 384, "erfc_inv", ["1e-100000", "1e-100", "0.1", "0.5", near,
                               "1.25", "1.5", "1.99"]
    yield 80, 6144, "normal_cdf", ["-25", "-15", "-8.5", "0.99", "8.5"]
    yield 80, 6144, "normal_inv", ["1e-100000", "1e-100", "0.001", mid, "0.999"]
    yield 80, 6144, "erf_inv", ["0.1", "-0.5", near]
    yield 80, 6144, "erfc_inv", ["1e-60", "0.75", "1.999999"]


if __name__ == "__main__":
    for p, maximum, op, values in cases():
        ctx = d.Context(prec=p, Emin=1-maximum, Emax=maximum, clamp=1, traps=[])
        for x in values:
            low = reference(op, x, 300)
            high = reference(op, x, 400)
            assert low == high, (op, x, low, high)
            print(p, op, x, *(finish(ctx, mode, high) for mode in modes))
