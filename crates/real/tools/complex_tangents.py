"""Generate independent Acb bounds for tangent and hyperbolic tangent."""

from itertools import product

import flint
from flint import acb, ctx

from complex_functions import real
from reference import dyadic

BITS = 1024
PLACES = 180
NEAR = "1.57079632679489661923132169163975144209858469968755"


def endpoints(value):
    lo = dyadic(value.lower()) * 10**PLACES
    hi = dyadic(value.upper()) * 10**PLACES
    left, right = lo // 1, -(-hi // 1)
    if not (left <= lo <= hi <= right and right - left <= 1):
        raise ValueError(value)
    return f"{left}e-{PLACES}", f"{right}e-{PLACES}"


def points():
    yield from product(("1", "1.5", NEAR, "2"), ("0.5", "1", "2"))
    yield from product(("-2", "0", "2"), repeat=2)
    yield "1e-20", "-1e-18"
    yield "-18", "15"
    yield "0.003", "-9.25"
    for offset in ("0", "1e-30", "-1e-50"):
        yield NEAR, offset
        yield offset, NEAR


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x y followed by real and imaginary lower/upper pairs for tan tanh")
    for x, y in points():
        z = acb(real(x), real(y))
        values = [z.tan(), z.tanh()]
        print(x, y, *(e for v in values for c in (v.real, v.imag) for e in endpoints(c)))


if __name__ == "__main__":
    main()
