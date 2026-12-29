"""Generate crates/numkit/tests/real/lognormal_pdf.txt with python-flint 0.9."""

from flint import arb, ctx

ctx.dps = 360


def density(x, mu, sigma):
    if x <= 0:
        return arb(0)
    z = (x.log() - mu) / sigma
    return (-z * z / 2).exp() / (x * sigma * (2 * arb.pi()).sqrt())


def bracket(x):
    if x == 0:
        return "0", "0"
    exponent = int(x.log_base(10).floor().unique_fmpz()) - 269
    scaled = x / arb(10) ** exponent
    lo = int(scaled.lower().floor().unique_fmpz())
    hi = int(scaled.upper().ceil().unique_fmpz())
    assert hi == lo + 1
    return f"{lo}e{exponent}", f"{hi}e{exponent}"


for row in [
    "0.1 2 0 1",
    "0.2 0.3 0 1",
    "1 3 0 1",
    "1 2 1 1",
    "-2 2 1 1",
    "0 1 1 1",
    "0.75 4.125 0.3 0.25",
    "1e-36 1e-22 -2 8",
    "1 1 0 1e-999999999999999999",
    "1 1 0 1e999999999999999999",
    "1e-999999999999999980 1e-999999999999999980 -2302585090848079600 1",
    "1e-1000000000000000400 1e-1000000000000000400 -2302585090848080600 1",
]:
    a, b, mu, sigma = map(arb, row.split())
    left = density(a, mu, sigma)
    right = density(b, mu, sigma)
    lo, hi = left.min(right), left.max(right)
    if a != b:
        mode = (mu - sigma * sigma).exp()
        if a <= mode <= b:
            hi = hi.max(density(mode, mu, sigma))
        else:
            assert mode < a or mode > b
    print(row, *bracket(lo), *bracket(hi))
