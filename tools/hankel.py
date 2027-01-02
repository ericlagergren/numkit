"""Enclose integer-order Hankel functions through complex K with python-flint 0.9.0."""

from pathlib import Path

from flint import acb, arb, ctx


def limits(x, digits):
    exponent = int(x.abs_upper().log_base(10).mid().floor().unique_fmpz())
    places = digits - exponent
    scaled = x * arb(10)**places
    k = scaled.floor().unique_fmpz()
    if k is None or not k < scaled < k + 1:
        raise ArithmeticError(x)
    return f"{k}e{-places}", f"{k+1}e{-places}"


def hankel(n, x, sign):
    # With u = -i for H1 and +i for H2, H = 2 u^(n+1) K_n(u x) / π.
    u = acb(0, sign)
    return 2 * u**((n+1) % 4) * (u*x).bessel_k(abs(n)) / arb.pi()


def generate():
    for n, text in [
        (0, "1e-1000"), (0, "0.125"), (0, "1"),
        (0, "0.89357696627916752158488710205833824122514686193001"),
        (0, "0.89357696627916752158488710205833824122514686193002"),
        (0, "2.40482555769577276862163187932645464312424490914596"),
        (0, "2.40482555769577276862163187932645464312424490914597"),
        (1, "0.125"), (1, "1.25"), (1, "2.19714132603101703514903356269896627305301833150033419"),
        (2, "2"), (3, "0.8"), (7, "12.75"), (32, "7"), (64, "0.25"), (64, "64"),
        (-1, "1.5"), (-13, "8.25"), (-20, "11.75"), (-64, "64"),
        (1, "64.01"), (-64, "672"), (1, "672.01"), (-3, "70000"),
        (65, "1"), (-65, "1"), (0, "1e-1001"), (200, "150.5"),
    ]:
        ctx.dps = {"1e-1000": 2250, "1e-1001": 2250, "672": 720, "672.01": 720}.get(text, 560)
        x = arb(text)
        h1, h2 = hankel(n, x, -1), hankel(n, x, 1)
        if not h1.overlaps(h2.conjugate()):
            raise ArithmeticError(n, text)
        # Store common enclosures for H1 and conjugate(H2). At 10^-1000
        # the real part lies only about 10^-2000 below one.
        digits = 320 if text in ("64", "672") else 100
        re = h1.real.union(h2.real)
        im = h1.imag.union(-h2.imag)
        real_digits = {"1e-1000": 2000, "1e-1001": 2002}.get(text, digits)
        yield " ".join([str(n), text, *limits(re, real_digits), *limits(im, digits)])


if __name__ == "__main__":
    path = Path("crates/numkit/tests/hankel.txt")
    path.write_text("\n".join(generate()) + "\n")
