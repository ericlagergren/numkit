"""Reference exp(x) and exp(x-x^4) directly with Arb, without Taylor models."""

import flint
from flint import arb, ctx

from erf import endpoints
from reference import BITS, PLACES

if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# i exp(x).lower exp(x).upper exp(x-x^4).lower exp(x-x^4).upper for x=i/32")
    for i in range(-4, 5):
        x = arb(i) / 32
        print(i, *endpoints(x.exp()), *endpoints((x - x**4).exp()))
