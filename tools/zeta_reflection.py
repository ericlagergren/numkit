"""Generate Arb brackets for reflected zeta with python-flint 0.9.0."""

from flint import arb, ctx


def midpoint_inputs():
    """Adjacent decimals that map to opposite sides of -1/4."""
    scale = 10**96
    lo, hi = -4 * scale // 10, -39 * scale // 100
    target = arb("-0.25")
    while hi - lo > 1:
        k = (lo + hi) // 2
        value = (arb(k) / scale).zeta()
        if value < target:
            lo = k
        elif value > target:
            hi = k
        else:
            raise ArithmeticError("midpoint input is undecided")
    return f"{lo}e-96", f"{hi}e-96"


def generate():
    ctx.dps = 180
    left, right = midpoint_inputs()
    ctx.dps = 500
    for x, digits, bracket in [
        ("-1.5", 257, 257),
        ("-1025.5", 320, 320),
        ("-1024." + "0" * 119 + "1", 300, 300),
        (left, 1, 105),
        (right, 1, 105),
    ]:
        y = arb(x).zeta()
        exponent = int(y.abs_upper().log_base(10).floor().unique_fmpz())
        scale = bracket + 16 - exponent
        scaled = y * arb(10)**scale
        k = scaled.floor().unique_fmpz()
        if k is None or not k < scaled < k + 1:
            raise ArithmeticError(x)
        print(x, digits, f"{k}e{-scale}", f"{k + 1}e{-scale}")


if __name__ == "__main__":
    generate()
