"""Acb quadrature on straight paths, with branch checks for the logarithm."""

from itertools import product

import flint
from flint import acb, ctx

from erf import endpoints
from reference import BITS, PLACES


def samples():
    start = acb(-2, 1) / 4
    stop = acb(6, -1) / 8
    for u, v, w, t in product((-1, 1), repeat=4):
        a = acb(32 + u, 8 + v) / 16
        b = acb(8 + w, -12 + t) / 32
        c = acb(1, -2) / 32

        def polynomial(z):
            return a + z * (b + c * z * z)

        reciprocal = acb.integral(lambda z, _: 1 / polynomial(z), start, stop)
        log = acb.integral(lambda z, flag: polynomial(z).log(analytic=flag), start, stop)
        yield reciprocal.real, reciprocal.imag, log.real, log.imag


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# reciprocal.re reciprocal.im log.re log.im (lower and upper)")
    for values in samples():
        print(*(bound for value in values for bound in endpoints(value)))
