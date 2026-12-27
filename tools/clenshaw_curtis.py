"""Solve the interpolatory moment equations independently with Arb."""

import flint
from flint import arb, arb_mat, ctx

PLACES = 100
SCALE = 10**PLACES


def decimal(x):
    """Require a unique nearest decimal at 100 places."""
    n = (x * SCALE + arb(1) / 2).floor().unique_fmpz()
    if n is None or not abs(x * SCALE - arb(n)) < arb(1) / 2:
        raise ValueError(f"uncertain reference for {x}")
    n = int(n)
    whole, part = divmod(abs(n), SCALE)
    sign = "-" if n < 0 else ""
    return f"{sign}{whole}.{part:0{PLACES}d}".rstrip("0").rstrip(".")


def rule(n):
    nodes = [-(arb(j) / n).cos_pi() for j in range(n + 1)]
    # Solve V w = m in the monomial basis, independently of the
    # implementation's even Chebyshev expansion and half-angle nodes.
    matrix = arb_mat([[x**k for x in nodes] for k in range(n + 1)])
    moments = arb_mat([[arb(2) / (k + 1) if k % 2 == 0 else arb(0)] for k in range(n + 1)])
    weights = matrix.solve(moments)
    for j, x in enumerate(nodes):
        yield x, weights[j, 0]


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise SystemExit("Use python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec = 640
    print("# python-flint 0.9.0 FLINT 3.6.0 bits=640 places=100")
    print("# degree node weight")
    for degree in (2, 4, 8, 16, 32):
        for x, w in rule(degree):
            print(degree, decimal(x), decimal(w))
    print("exp", decimal(arb(1).exp() - 1))
    print("rational", decimal(arb.pi() / 2))
    print("gaussian", decimal(arb.pi().sqrt() * arb(1).erf()))


if __name__ == "__main__":
    main()
