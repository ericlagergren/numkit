"""Generate large order Bessel brackets with python-flint 0.9.0."""
from flint import arb, ctx


def rows():
    # Smallest order using the blocked product and a reflected argument.
    yield "all", "j", 257, "17", 48
    yield "all", "i", -257, "-17", 48
    for n in (65536, 131072, 262144, 524288):
        yield "nearest", "j", n, "17", 48
    yield "nearest", "j", 65536, "928", 512
    yield "nearest", "i", -1539948, "17", 34
    yield "nearest", "j", 1539948, "17", 34
    # Bracket half the 10^-269 minimum at p=3, emin=-267.
    target = arb("5e-270")
    z = arb("17.2")
    for _ in range(11):
        derivative = (z.bessel_j(256) - z.bessel_j(258)) / 2
        z = (z - (z.bessel_j(257) - target) / derivative).mid()
    k = int((z * arb(10)**80).floor().unique_fmpz())
    a, b = f"{k}e-80", f"{k+1}e-80"
    assert arb(a).bessel_j(257) < target < arb(b).bessel_j(257)
    yield "tiny", "j", 257, a, 3
    yield "tiny", "j", 257, b, 3


def generate():
    ctx.dps = 700
    for group, kind, n, text, digits in rows():
        x = arb(text)
        y = getattr(x, "bessel_" + kind)(n)
        exponent = int(y.abs_upper().log_base(10).mid().floor().unique_fmpz())
        scale = max(digits + 24, 100) - exponent
        scaled = y * arb(10)**scale
        k = scaled.floor().unique_fmpz()
        if k is None or not k < scaled < k + 1:
            raise ArithmeticError(kind, n, text)
        print(group, kind, n, text, digits, f"{k}e{-scale}", f"{k+1}e{-scale}")


if __name__ == "__main__":
    generate()
