"""Arb checks for measured beta CDF and survival, python-flint 0.9."""

from flint import arb, ctx


def samples():
    for i, j in [(1, 1), (1, 129), (129, 1), (3, 126), (64, 65), (63, 67)]:
        for x in ["1e-131", "0.125", "0.75", "0." + "9" * 113]:
            yield i, j, x
    for i, j in [(1, 129), (129, 1)]:
        for k in [-1, 0, 1]:
            yield i, j, f"{5 * 10**99 + k}e-100"
    yield 1, 65, "1e-1000000000000000400"


def generate():
    for i, j, arg in samples():
        a, b, x = arb(i) / 2, arb(j) / 2, arb(arg)
        if x > arb(1) / 2:
            p = (1 - x).beta_lower(b, a, regularized=True)
            side = "sf"
        else:
            p = x.beta_lower(a, b, regularized=True)
            side = "cdf"
        digits = 300 if arg.endswith("e-100") else 78
        e = int(p.log_base(10).floor().unique_fmpz()) - digits
        scaled = p / arb(10)**e
        lo = int(scaled.lower().floor().unique_fmpz())
        hi = int(scaled.upper().ceil().unique_fmpz())
        assert hi == lo + 1
        print(i, j, arg, side, f"{lo}e{e}", f"{hi}e{e}")


if __name__ == "__main__":
    ctx.dps = 440
    generate()
