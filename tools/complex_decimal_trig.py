"""Acb enclosures of circular and hyperbolic complex decimal components."""

import flint
from flint import acb, ctx

from complex_decimal_functions import endpoints, value


if __name__ == "__main__":
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 768
    grid = [(x, y) for x in (-2, 0, 2) for y in (-3, -1, 0, 1, 3)]
    grid.extend([
        ("-2.1", "0.000001"),
        ("0.125", "1.57079"),
        ("7.7", "0.78"),
        ("-0.78", "7.7"),
        ("-8", "-6.2"),
        ("1e-20", "1e-20"),
        ("-1e-23", "1e-23"),
        ("1.57079632679489661923132169", "1e-26"),
        ("-1e-26", "-1.57079632679489661923132169"),
    ])
    for x, y in grid:
        z = acb(value(x), value(y))
        functions = z.sin(), z.cos(), z.tan(), z.sinh(), z.cosh(), z.tanh()
        parts = [v for w in functions for v in (w.real, w.imag)]
        print(x, y, *(s for v in parts for s in endpoints(v, 144)))
