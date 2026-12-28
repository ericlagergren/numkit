"""Arb formal compositions at a nonzero constant. Run from the workspace root."""

import flint
from flint import arb, arb_series, ctx

from erf import endpoints
from reference import BITS, PLACES


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    ctx.cap = 13
    p = arb_series([arb(7) / 4, -arb(5) / 4, 2, -arb(1) / 8])
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# series degree lower upper for p = 7/4 - 5x/4 + 2x^2 - x^3/8")
    pos, neg = p.exp(), (-p).exp()
    for name, series in zip(("recip", "exp", "ln", "sin", "cos", "sinh", "cosh"),
                            (p.inv(), pos, p.log(), p.sin(), p.cos(),
                             (pos - neg) / 2, (pos + neg) / 2), strict=True):
        for i in range(ctx.cap):
            print(name, i, *endpoints(series[i]))
