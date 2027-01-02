"""Independent Arb references for decimal Gauss–Legendre quadrature."""

import flint
from flint import arb, ctx

PLACES = 125
SCALE = 10**PLACES


def decimal(x):
    """Round to nearest only after the whole enclosure selects a single cell."""
    n = (x * SCALE + arb(1) / 2).floor().unique_fmpz()
    if n is None:
        raise ValueError(f"insufficient precision for {x}")
    n = int(n)
    if not abs(x * SCALE - arb(n)) < arb(1) / 2:
        raise ValueError(f"uncertain decimal cell for {x}")
    whole, fraction = divmod(abs(n), SCALE)
    sign = "-" if n < 0 else ""
    return f"{sign}{whole}.{fraction:0{PLACES}d}".rstrip("0").rstrip(".")


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 640
    print("# python-flint 0.9.0 FLINT 3.6.0 bits=640 places=125")
    print("# order zero_based_index node weight")
    for n in (1, 2, 3, 8, 17, 32, 128, 129):
        edge = n // 2 - 1
        indices = range(n) if n < 128 else (0, 1, *range(edge, n - edge), n - 2, n - 1)
        for i in indices:
            x, w = arb.legendre_p_root(n, n - 1 - i, weight=True)
            print(n, i, decimal(x), decimal(w))
    print("exp", decimal(arb(1).exp() - 1))
    print("cos", decimal(arb(1).sin()))
    print("gaussian", decimal(arb.pi().sqrt() * arb(1).erf()))


if __name__ == "__main__":
    main()
