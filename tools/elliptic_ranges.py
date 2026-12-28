"""Measured complete elliptic integral samples using python-flint 0.9."""

from flint import acb, ctx


def windows():
    yield "-1e100", "-1e80"
    yield "-12.375", "-0.125"
    yield "-2", "0.5"
    yield "-1e-100", "1e-100"
    yield "0", "0.625"
    yield "0.375", "0.9375"
    yield "0.99999", "0." + "9" * 70
    yield "0." + "9" * 119, "0." + "9" * 120


def bounds(a, b, function):
    scale = 10**220
    lows, highs = [], []
    for j in range(9):
        m = ((8 - j) * acb(a) + j * acb(b)) / 8
        value = function(m)
        assert value.is_finite() and value.imag.contains(0)
        y = value.real * scale
        lows.append(int(y.lower().floor().unique_fmpz()))
        highs.append(int(y.upper().ceil().unique_fmpz()))
    return f"{min(lows)}e-220", f"{max(highs)}e-220"


if __name__ == "__main__":
    ctx.dps = 520
    for a, b in windows():
        print(a, b, *bounds(a, b, acb.elliptic_k), *bounds(a, b, acb.elliptic_e))
