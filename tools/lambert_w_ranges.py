"""Finite Lambert W windows on both branches using python-flint 0.9."""

from flint import arb, ctx


def windows():
    grid = 10**100
    nearest = int((arb(-1).exp() * grid).floor().unique_fmpz())
    yield f"-{nearest}e-100", f"-{nearest - 1}e-100"
    yield "-0.36787944117144232159", "-0.367"
    yield "-0.35", "-0.24999"
    yield "-0.3", "-0.1"
    yield "-0.1", "-1e-60"


def bounds(a, b, branch):
    x = arb(a).lambertw(branch)
    y = arb(b).lambertw(branch)
    if branch == -1:
        x, y = y, x
    assert x < y
    scale = 10**180
    low = int((x * scale).lower().floor().unique_fmpz())
    high = int((y * scale).upper().ceil().unique_fmpz())
    return f"{low}e-180", f"{high}e-180"


if __name__ == "__main__":
    ctx.dps = 400
    for left, right in windows():
        print(left, right, *bounds(left, right, 0), *bounds(left, right, -1))
