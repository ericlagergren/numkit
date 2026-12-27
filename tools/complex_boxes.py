"""Independent Cartesian quotient and modulus witnesses using python-flint 0.9.0."""

from flint import acb, ctx


def endpoints(x):
    """Place the complete Arb ball strictly between adjacent decimals."""
    scaled = x * 10**80
    lower = scaled.floor().unique_fmpz()
    if lower is None or not lower < scaled < lower + 1:
        raise ArithmeticError(x)
    return f"{lower}e-80 {lower + 1}e-80"


def generate():
    ctx.dps = 150
    # All quotient components are nonterminating. The moduli are irrational.
    for a, b, c, d in [
        ("1", "2", "2", "-3"),
        ("1", "-2", "2", "3"),
        ("-3", "1e-20", "-7", "0.5"),
        ("-3", "-1e-20", "-7", "-0.5"),
        ("-0.0625", "0.015625", "3", "0"),
        ("-99.125", "-100", "0", "-7"),
        ("1e10", "1e-10", "1e-5", "5e-5"),
    ]:
        z = acb(a, b)
        quotient = z / acb(c, d)
        yield a, b, c, d, endpoints(quotient.real), endpoints(quotient.imag), endpoints(abs(z))


if __name__ == "__main__":
    for case in generate():
        print(*case)
