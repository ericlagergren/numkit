"""Regenerate normal_tails.txt with python-flint 0.9.0 and Arb."""

from flint import arb, ctx


def bounds(value):
    """Strict enclosure between adjacent 125-digit decimal numbers."""
    power = (value.log() / arb(10).log()).floor().unique_fmpz()
    if power is None:
        raise ArithmeticError(value)
    exponent = int(power) - 124
    scaled = value * arb(10) ** (-exponent)
    lower = scaled.floor().unique_fmpz()
    if lower is None or not lower < scaled < lower + 1:
        raise ArithmeticError(value)
    return f"{lower}e{exponent} {lower + 1}e{exponent}"


def generate():
    ctx.dps = 240
    # At p=16 the survival series switches to a fraction at sqrt(128).
    points = (
        "-20", "-8.5", "-1", "-1e-70", "0", "1e-70", "0.125", "1", "4", "10",
        "11.313708", "11.313709", "12", "16", "20", "38", "42", "100", "100000",
    )
    for text in points:
        x = arb(text)
        if x != 0:
            yield "sf", text, bounds((x / arb(2).sqrt()).erfc() / 2)
        yield "pdf", text, bounds((-x * x / 2).exp() / (2 * arb.pi()).sqrt())
    # A nonzero density whose adjusted exponent needs more than 32 bits.
    yield "pdf", "1e9", bounds(arb(-5 * 10**17).exp() / (2 * arb.pi()).sqrt())


if __name__ == "__main__":
    for op, x, endpoints in generate():
        print(op, x, endpoints)
