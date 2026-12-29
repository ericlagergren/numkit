"""Arb square root and reciprocal square root series and signed errors."""

from itertools import product

import flint
from flint import arb, arb_series, ctx

from erf import endpoints
from reference import BITS, PLACES


def samples():
    for a, b, c, d in product((-1, 1), repeat=4):
        p = [arb(3 + a) / 2, arb(b) / 2, arb(c) / 4, 0, 0, arb(d) / 16]
        f = arb_series(p)
        row = {}
        for name, q in (("sqrt", f.sqrt()), ("rsqrt", f.rsqrt())):
            for n in range(ctx.cap):
                row[name, "coeff", n] = q[n]
            for i in (-8, -3, 1, 6):
                x = arb(i) / 8
                value = sum(v * x**j for j, v in enumerate(p))
                y = value.sqrt() if name == "sqrt" else value.rsqrt()
                row[name, "value", i] = y
                for n in (0, 2, 5, 8):
                    row[name, n, i] = y - sum(q[j] * x**j for j in range(n + 1))
        yield row


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    ctx.cap = 9
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# function coeff degree or value/order i (x=i/8), hull over 16 corners")
    rows = list(samples())
    for key in rows[0]:
        low = min(row[key].lower() for row in rows)
        high = max(row[key].upper() for row in rows)
        print(*key, endpoints(low)[0], endpoints(high)[1])
