"""Independent real Ei and E_n enclosures from python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def cases():
    root = (
        "0.372507410781366634461991866580119133535689497771654051555657435"
        "242200120636201854384926049951548942392464741"
    )
    assert arb(root + "0").ei() < 0 < arb(root + "1").ei()
    for x in [
        "-128", "-45", "-10.5", "-1", "-1e-100", "1e-100", "0.25",
        root + "0", root + "1", "0.5", "1", "3.75", "42", "128",
    ]:
        yield "ei", x, arb(x).ei()
    # Adjacent grid arguments around the inverse of a 40-digit midpoint
    # near Ei(500). The initial asymptotic interval straddles the midpoint.
    k = int(
        "50000000000000000000000000000000000000000000470688753633211893717887"
        "45701171267110347150376510119382167"
    )
    below, above = f"{k}e-100", f"{k+1}e-100"
    midpoint = arb("28128213978862943374749315178964386976935e174")
    assert arb(below).ei() < midpoint < arb(above).ei()
    assert arb(2302585092994045726).ei() < arb(10)**(10**18) < arb(2302585092994045727).ei()
    # At 40 and 256 requested digits the asymptotic cutoffs are
    # 468 and 1764. exp(x) itself overflows at the final argument.
    for x in [
        "128.000000000000000000000000000001", "256", "467.999", "468",
        "468.001", below, above, "1763.999", "1764", "1e6", "2302585092994045726",
    ]:
        yield "ei", x, arb(x).ei()
    # At 40 digits the last magnitude produces less than one ulp
    # at the bottom of the subnormal range.
    for x in ["-128.0001", "-256", "-1e6", "-2302585092994045730"]:
        yield "ei", x, arb(x).ei()
    for n, x in [
        (0, "1e-60"), (0, "0.75"), (0, "128"),
        (1, "1e-100"), (1, "1"), (1, "128"), (2, "1e-100"), (2, "0.5"),
        (3, "0.015625"), (4, "3"), (8, "12.5"), (16, "0.75"), (32, "72"),
        (64, "1e-100"), (64, "1"), (64, "128"),
        (0, "128.0001"), (1, "128.0001"), (64, "128.0001"),
        (3, "129"), (1, "256"), (32, "256"), (64, "256"),
        (64, "1e6"), (0, "2302585092994045700"), (1, "2302585092994045730"),
        (64, "2302585092994045730"),
    ]:
        yield str(n), x, arb(x).expint(n)


def generate():
    ctx.dps = 540
    for name, text, value in cases():
        places = 340 if text in ("-128", "128") else 240
        if abs(arb(text)) > 128:
            # Use a floating scale even when the exponent exceeds 10^17.
            places = 300 - (abs(value).log() / arb(10).log()).floor().unique_fmpz()
            scaled = value * arb(10)**places
        else:
            scaled = value * 10**places
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(name, text)
        yield f"{name} {text} {n}e{-places} {n+1}e{-places}"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/exp_integrals.txt")
    path.write_text("\n".join(generate()) + "\n")
