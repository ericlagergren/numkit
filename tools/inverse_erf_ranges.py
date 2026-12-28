"""Independent paired inverse error values in python-flint 0.9."""

from flint import arb, ctx


def samples():
    for d, t in [
        ("1e-100", "0." + "9" * 100),
        ("1e-20", "0." + "9" * 20),
        ("0.125", "0.875"),
        ("-0.5", "1.5"),
        ("0.9", "0.1"),
        ("-0.9999", "1.9999"),
        ("0." + "9" * 80, "1e-80"),
        ("0." + "9" * 890, "1e-890"),
    ]:
        a, b = arb(d).erfinv(), arb(t).erfcinv()
        assert a.overlaps(b)
        v = a.union(b)
        e = int(abs(v).log_base(10).floor().unique_fmpz()) - 160
        z = v / arb(10)**e
        lo = z.lower().floor().unique_fmpz()
        hi = z.upper().ceil().unique_fmpz()
        yield d, t, f"{int(lo)}e{e}", f"{int(hi)}e{e}"


if __name__ == "__main__":
    ctx.dps = 1170
    for row in samples():
        print(*row)
