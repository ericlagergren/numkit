"""Generate first-kind Bessel regression brackets with python-flint 0.9.0."""

from bessel_large import evaluate
from flint import arb, ctx


def rows():
    yield "all", "j", 257, "928.01", 34
    yield "all", "j", -257, "-70000", 48
    yield "all", "i", 0, "928.01", 34
    yield "all", "i", -3, "-929", 34
    yield "all", "i", 0, "2000000", 48
    yield "directed", "i", 40, "1234567.125", 48
    yield "directed", "i", 257, "-20000", 48
    yield "directed", "j", 70000, "1e10", 48
    yield "directed", "j", 1539949, "17", 48
    yield "directed", "i", -1539949, "-17", 48
    yield "all", "j", -2147483648, "1", 48
    yield "all", "i", 2147483647, "-17", 48
    yield "nearest", "j", 1000, "929", 97
    yield "nearest", "i", 70, "928.01", 512
    yield "nearest", "j", 1000, "2500", 23


def generate():
    ctx.dps = 800
    for group, kind, n, text, digits in rows():
        y = evaluate(kind, n, text)
        exponent = int(y.abs_upper().log_base(10).floor().unique_fmpz())
        scale = digits + 24 - exponent
        scaled = y * arb(10)**scale
        k = scaled.floor().unique_fmpz()
        if k is None or not k < scaled < k + 1:
            raise ArithmeticError(kind, n, text)
        print(group, kind, n, text, digits, f"{k}e{-scale}", f"{k+1}e{-scale}")


if __name__ == "__main__":
    generate()
