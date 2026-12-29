"""Generate crates/numkit/tests/real/weibull_pdf.txt with python-flint 0.9."""

from flint import arb, ctx

ctx.dps = 450


def density(x, k, scale):
    if x == 0:
        assert k > 1
        return arb(0)
    ratio = x / scale
    return k / scale * ratio ** (k - 1) * (-(ratio ** k)).exp()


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
    "0 1 2 1",
    "0.1 2 2 1",
    "0.75 3 2 1",
    "0.2 0.3 2 1",
    "1 7 2.75 6.5",
    "0.15 0.8 0.5 0.125",
    "1 2 1 0.0625",
    "1e-122 1e-118 1." + "0" * 119 + "1 1",
    "0." + "9" * 100 + " 1." + "0" * 99 + "1 1e100 1",
    "2.31e-999999999999999961 2.31e-999999999999999961 1 1e-999999999999999979",
    "2e-1000000000000000400 2e-1000000000000000400 0.5 1",
    "1e-60 1e60 1e-80 1",
]:
    a, b, k, scale = map(arb, row.split())
    left = density(a, k, scale)
    right = density(b, k, scale)
    lo, hi = left.min(right), left.max(right)
    if k > 1:
        mode = scale * ((k - 1) / k) ** (1 / k)
        if a < mode < b:
            hi = hi.max(density(mode, k, scale))
        else:
            assert mode < a or mode > b
    print(row, *bracket(lo), *bracket(hi))
