"""Measured mixed F tails from Arb incomplete beta, python-flint 0.9."""

from flint import arb, ctx


def samples():
    for i, j in [(1, 1), (1, 2), (2, 1), (3, 2), (5, 7),
                 (62, 67), (63, 64), (65, 65), (129, 1), (1, 129)]:
        for arg in ["1e-120", "0.125", "17", "1e120"]:
            yield i, j, arg
    for n in [128, 129]:
        scale = 10**100
        for k in [-1, 0, 1]:
            yield 1, n, f"{n * scale + k}e-100"
        for k in [0, 1]:
            yield n, 1, f"{scale // n + k}e-100"
    for n in [1, 128, 129]:
        yield 1, n, "1e-1000000000000000400"
        yield n, 1, "1e1000000000000000400"


def generate():
    for i, j, arg in samples():
        u, v = arb(arg) * i, arb(j)
        a, b = arb(i) / 2, arb(j) / 2
        # Resolve the coordinate smaller than one half directly.
        # At the switch either side has a regular reference.
        if u > v:
            p = (v / (u+v)).beta_lower(b, a, regularized=True)
            side = "sf"
        else:
            p = (u / (u+v)).beta_lower(a, b, regularized=True)
            side = "cdf"
        digits = 300 if i == 1 and j == 129 and arg.endswith("e-100") else 78
        e = int(p.log_base(10).floor().unique_fmpz()) - digits
        scaled = p / arb(10)**e
        lo = int(scaled.lower().floor().unique_fmpz())
        hi = int(scaled.upper().ceil().unique_fmpz())
        assert hi == lo + 1
        print(i, j, arg, side, f"{lo}e{e}", f"{hi}e{e}")


if __name__ == "__main__":
    ctx.dps = 396
    generate()
