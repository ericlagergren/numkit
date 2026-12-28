"""Standard normal and Cauchy densities with python-flint 0.9."""

from flint import arb, ctx


def values():
    # The last x has normal density about 3.5 output units at
    # precision seven near the edge of the decimal exponent range.
    for arg in [
        "0", "0.0001", "0.625", "0.999999999999999999", "1",
        "1.000000000000000001", "7.25", "12", "64", "1000", "1e6",
        "2145966026", "2145966026.28934724398910614633957221313238682",
    ]:
        x = arb(arg)
        normal = (-x*x/2).exp() / (2*arb.pi()).sqrt()
        cauchy = 1 / (arb.pi() * (1 + x*x))
        digits = 285 if arg == "0.625" else 72
        yield arg, *bounds(normal, digits), *bounds(cauchy, digits)


def bounds(y, digits):
    e = int(y.log_base(10).floor().unique_fmpz()) - digits
    scaled = y / arb(10)**e
    lo = int(scaled.lower().floor().unique_fmpz())
    hi = int(scaled.upper().ceil().unique_fmpz())
    assert lo + 1 == hi
    return f"{lo}e{e}", f"{hi}e{e}"


if __name__ == "__main__":
    ctx.dps = 360
    for row in values():
        print(*row)
