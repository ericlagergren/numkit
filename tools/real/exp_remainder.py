"""Arb values and actual analytic remainders, independent of the residual bound."""

from itertools import product

import flint
from flint import arb, arb_series, ctx

from erf import endpoints
from reference import BITS, PLACES


def samples(x):
    for a, b, c, d in product((-1, 1), repeat=4):
        p = [arb(a) / 8, arb(b) / 2, arb(c) / 4, 0, 0, arb(d) / 16]
        q = arb_series(p).exp()
        value = sum(v * x**i for i, v in enumerate(p)).exp()
        yield [value] + [value - sum(q[i] * x**i for i in range(n + 1))
                         for n in (0, 2, 5, 8)]


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    ctx.cap = 9
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x=i/8. Hull across 16 corners for exp(P) and errors at orders 0, 2, 5, 8")
    for i in (-8, -6, -4, -2, -1, 0, 2, 4, 6):
        for tag, values in zip(("exp", 0, 2, 5, 8),
                               zip(*samples(arb(i) / 8), strict=True), strict=True):
            low = min(y.lower() for y in values)
            high = max(y.upper() for y in values)
            print(i, tag, endpoints(low)[0], endpoints(high)[1])
