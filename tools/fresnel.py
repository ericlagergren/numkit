"""Enclose both normalized Fresnel functions with python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def generate():
    ctx.dps = 1050
    for text in [
        "-16", "-13.625", "-8", "-5.1", "-2", "-1.5", "-1",
        "-0.75", "-1e-25", "1e-25", "0.125", "0.9999999999999999",
        "1", "1.25", "1.5", "2.5", "4", "7.5", "12.25", "16", "16.001",
        "-17", "33.001", "100.125", "500.0001", "1e100",
        "10000000000000000000000000000000000000001",
    ]:
        x = arb(text)
        places = (
            550 if text == "16" else
            850 if text in {"16.001", "500.0001"} else
            350 if text == "1e100" else
            185
        )
        row = [text]
        for f in (x.fresnel_c, x.fresnel_s):
            scaled = f(normalized=True) * 10**places
            n = scaled.floor().unique_fmpz()
            if n is None or not n < scaled < n + 1:
                raise ArithmeticError(text)
            row += [f"{n}e-{places}", f"{n+1}e-{places}"]
        yield " ".join(row)


if __name__ == "__main__":
    Path("crates/numkit/tests/fresnel.txt").write_text("\n".join(generate()) + "\n")
