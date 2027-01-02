"""Bound Si and Ci using python-flint 0.9.0. Run from the project root."""

from pathlib import Path

from flint import arb, ctx


def generate():
    ctx.dps = 1050
    # Adjacent decimal arguments on opposite sides of the first Ci zero.
    root = (
        "0.616505485620716233797110404100172747539495898181665330572120721124"
        "75315977495403395616456169034030125034133727538623902103502762424"
    )
    assert arb(root + "6").ci() < 0 < arb(root + "7").ci()
    for text in [
        "1e-80", "0.1", "0.5", root + "6", root + "7",
        "0.9999999999999999", "1", "1.0000000000000001", "1.5",
        "3.141592653589793", "3.384180422551186426397851146402060435360416781",
        "4.5", "12.75", "32", "50.25", "111", "128", "128.001", "720",
        "4096.125", "50000.0625", "1e90",
    ]:
        x = arb(text)
        places = (
            560 if text == "128" else
            850 if text in {"128.001", "50000.0625"} else
            280
        )
        row = [text]
        for value in (x.si(), x.ci()):
            scaled = value * 10**places
            n = scaled.floor().unique_fmpz()
            if n is None or not n < scaled < n + 1:
                raise ArithmeticError(text)
            row += [f"{n}e-{places}", f"{n+1}e-{places}"]
        yield " ".join(row)


if __name__ == "__main__":
    path = Path("crates/numkit/tests/trig_integrals.txt")
    path.write_text("\n".join(generate()) + "\n")
