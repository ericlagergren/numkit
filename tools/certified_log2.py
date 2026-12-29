"""Strict log2 enclosures from python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def arguments(two):
    for text in [
        "0.1", "0.9999999", "1.0000001", "1.5", "3", "10",
        "1e999999999999999999", "1e-999999999999999999",
    ]:
        yield text, arb(text).log() / two
    # Consecutive grid arguments bracketing a 34-digit rounding midpoint.
    target = ((arb(3).log() / two * 10**33).floor() + arb("0.5")) / 10**33
    n = ((target * two).exp() * 10**100).floor().unique_fmpz()
    a, b = f"{n}e-100", f"{n+1}e-100"
    assert arb(a).log() / two < target < arb(b).log() / two
    for text in [a, b]:
        yield text, arb(text).log() / two
    # Keep the displacement separate from one, even in the reference.
    for delta in ["1e-5000", "-1e-5000"]:
        yield "shift=" + delta, arb(delta).log1p() / two


def generate():
    ctx.dps = 360
    for text, value in arguments(arb(2).log()):
        exponent = (abs(value).log() / arb(10).log()).floor().unique_fmpz() - 200
        scaled = value / arb(10)**exponent
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(text)
        yield f"{text} {n}e{exponent} {n+1}e{exponent}"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/certified_log2.txt")
    path.write_text("\n".join(generate()) + "\n")
