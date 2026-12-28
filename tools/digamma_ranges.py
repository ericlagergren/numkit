"""Independent digamma windows from python-flint 0.9."""

from flint import arb, ctx


def windows():
    yield "-63.99999999999", "-63.1"
    yield "-32.99", "-32.01"
    yield "-4.6", "-4.01"
    yield "-0.875", "-0.0625"
    yield "1e-120", "0.0625"
    yield "1.46163214496836234126", "1.46163214496836234127"
    yield "0.125", "32"
    yield "1000", "1e400"
    # Approach −8 from each side on the 10^-220 grid.
    for sign in (-1, 1):
        a, b = sorted((-8 * 10**220 + sign * 3, -8 * 10**220 + sign * 7))
        yield f"{a}e-220", f"{b}e-220"


def bounds(a, b):
    x, y = arb(a), arb(b)
    values = [((x * (8 - j) + y * j) / 8).digamma() for j in range(9)]
    assert all(p < q for p, q in zip(values, values[1:]))
    lo = (values[0] * 10**185).lower().floor().unique_fmpz()
    hi = (values[-1] * 10**185).upper().ceil().unique_fmpz()
    return f"{int(lo)}e-185", f"{int(hi)}e-185"


if __name__ == "__main__":
    ctx.dps = 780
    for a, b in windows():
        print(a, b, *bounds(a, b))
