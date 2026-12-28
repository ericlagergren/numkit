"""Independent Acb references for both power branches at the cut."""

from itertools import product

import flint
from flint import acb, ctx

from complex_functions import BITS, PLACES, endpoints, real


def samples():
    for x, y in product(("-3", "-2", "-1"), ("-0.25", "0", "0.25")):
        for a, b in product(("0.25", "0.75"), ("-0.375", "0.375")):
            yield x, y, a, b
        yield x, y, "0.4", "0.125"
    yield "-1", "1e-24", "-1.75", "0.01"
    yield "-1", "-1e-24", "-1.75", "0.01"
    yield "0.1", "2.3", "-2.2", "1.1"
    yield "0.1", "0.1", "0.25", "-0.25"
    yield "-0.1", "-0.1", "0.75", "0.25"
    yield "0", "-1", "1.2", "0.2"
    yield "2", "0", "0", "1"
    yield "1e-20", "1e-21", "0.25", "-0.5"


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = BITS
    print(f"# python-flint 0.9.0 FLINT 3.6.0 bits={BITS} places={PLACES}")
    print("# x y a b then real/imaginary bounds, with lower branch appended on the cut")
    for x, y, a, b in samples():
        z = acb(real(x), real(y))
        w = acb(real(a), real(b))
        images = [z**w]
        if y == "0" and x.startswith("-"):
            images.append((z ** w.conjugate()).conjugate())
        print(x, y, a, b, *(e for v in images for c in (v.real, v.imag) for e in endpoints(c)))


if __name__ == "__main__":
    main()
