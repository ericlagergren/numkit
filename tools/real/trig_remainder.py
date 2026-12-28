"""Arb witnesses for both values and the squared norm of the joint tail."""

import argparse
from itertools import product

import flint
from flint import arb, arb_series, ctx

from erf import endpoints
from reference import BITS, PLACES


def samples(x, hyperbolic):
    for a, b, c, d in product((-1, 1), repeat=4):
        p = [arb(3 + a) / 2, arb(b) / 2, arb(c) / 4, 0, 0, arb(d) / 16]
        series = arb_series(p)
        value = sum(v * x**i for i, v in enumerate(p))
        if hyperbolic:
            pos, neg = series.exp(), (-series).exp()
            sine, cosine = (pos - neg) / 2, (pos + neg) / 2
            s, c = value.sinh_cosh()
        else:
            sine, cosine = series.sin_cos()
            s, c = value.sin_cos()
        row = [s, c]
        for n in (0, 2, 5, 8):
            es = s - sum(sine[i] * x**i for i in range(n + 1))
            ec = c - sum(cosine[i] * x**i for i in range(n + 1))
            row.append(es * es + ec * ec)
        yield row


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    ctx.cap = 9
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hyperbolic", action="store_true")
    hyperbolic = parser.parse_args().hyperbolic
    s, c = ("sinh", "cosh") if hyperbolic else ("sin", "cos")
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print(f"# x=i/8. Hull of {s}, {c} and squared norms at orders 0, 2, 5, 8")
    for i in (-8, -6, -4, -2, -1, 0, 2, 4, 6):
        for tag, values in zip((s, c, 0, 2, 5, 8),
                               zip(*samples(arb(i) / 8, hyperbolic), strict=True), strict=True):
            low = min(y.lower() for y in values)
            high = max(y.upper() for y in values)
            print(i, tag, endpoints(low)[0], endpoints(high)[1])
