"""Half-integer gamma density references via python-flint 0.9."""

from flint import arb, ctx


def samples():
    for df in range(1, 128, 2):
        shape = arb(df) / 2
        t = [1, 5, 17, 281, 945][(df // 2) % 5]
        x = arb(t) / 8
        # Chi-square density in its standard x-coordinate.
        y = x**(shape - 1) * (-x/2).exp() / (arb(2)**shape * shape.gamma())
        e = int(y.log_base(10).floor().unique_fmpz()) - (275 if df == 127 else 64)
        scaled = y / arb(10)**e
        lo = int(scaled.lower().floor().unique_fmpz())
        hi = int(scaled.upper().ceil().unique_fmpz())
        assert hi == lo + 1
        yield df, t, f"{lo}e{e}", f"{hi}e{e}"


if __name__ == "__main__":
    ctx.dps = 356
    for row in samples():
        print(*row)
