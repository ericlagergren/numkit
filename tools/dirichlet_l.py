"""Positive fractional Dirichlet L-values from Acb, python-flint 0.9."""

from flint import acb, arb, ctx, dirichlet_char


def samples():
    for q, index in [(1, 1), (5, 4)]:
        for side in [-1, 1]:
            yield q, index, f"{10**160 + side}e-160"
    for s in ["0.00000999", "0.00001", "0.00001001", "0.9499", "0.95", "1.05", "1.0501"]:
        yield 5, 4, s
    for s in ["0.00000999", "0.00001", "0.00001001"]:
        yield 30, 1, s
    for q, index in [(4, 3), (5, 4), (10, 9), (14, 13), (30, 1)]:
        yield q, index, "1e-1000"
    for q, index, s in [
        (2, 1, "0.99988"),
        (3, 2, "0.5"),
        (6, 5, "1.000001"),
        (8, 3, "1.25"),
        (12, 1, "0.5"),
        (24, 11, "8.25"),
        (32, 31, "63.875"),
    ]:
        yield q, index, s


def generate():
    for q, index, s in samples():
        ctx.dps = 3250 if s == "1e-1000" else 540
        chi = dirichlet_char(q, index)
        table = [int(chi(a).real.unique_fmpz()) for a in range(q)]
        encoded = "".join({0: "0", 1: "+", -1: "-"}[x] for x in table)
        value = acb(s).dirichlet_l(chi)
        assert value.imag.contains(0)
        x = value.real
        # Retain the displacement of ζ(1 ± 10^−160) from a power of ten.
        digits = 195 if q == 1 else 80
        if q == 4 and s == "1e-1000":
            # β(s) lies just above its terminating value of 1/2.
            assert arb(1) / 2 < x < arb(1) / 2 + arb("1e-999")
            continue
        e = int(abs(x).log_base(10).floor().unique_fmpz()) - digits
        scaled = x / arb(10)**e
        lo = int(scaled.lower().floor().unique_fmpz())
        hi = int(scaled.upper().ceil().unique_fmpz())
        assert hi == lo + 1 and lo < scaled < hi
        print(encoded, s, f"{lo}e{e}", f"{hi}e{e}")


if __name__ == "__main__":
    generate()
