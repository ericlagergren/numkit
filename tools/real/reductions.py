"""Generate outward Arb bounds for arguments beyond the default reduction limits."""

import flint
from flint import arb, ctx

from powers import endpoints
from reference import PLACES


def cases():
    for x in [2**32, -(2**32), 2**60, -(2**60)]:
        yield "exp", x, arb(x).exp()
    for x in [2**32, -(2**32)]:
        yield "sinh", x, arb(x).sinh()
        yield "cosh", x, arb(x).cosh()
    for x in [2**32, -(2**32), 10**40, -(10**40)]:
        yield "sin", x, arb(x).sin()
        yield "cos", x, arb(x).cos()
        yield "tan", x, arb(x).tan()
    for e in [10**18 - 1, 1 - 10**18]:
        yield "ln", f"1e{e}", e * arb(10).log()


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 896
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={ctx.prec} scaled places={PLACES}")
    print("# operation argument lower upper")
    for name, arg, result in cases():
        # Normalize before extracting rational endpoints. The full value
        # can have nearly 10^18 digits before the decimal point.
        e = int((abs(result).log() / arb(10).log()).floor().unique_fmpz())
        scaled = result / (arb(10) ** e)
        if not (scaled.is_finite() and abs(scaled) < 10):
            raise ValueError(name)
        lo, hi = endpoints(scaled)
        print(name, arg, f"{lo}e{e}", f"{hi}e{e}")
