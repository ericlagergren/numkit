"""Bound Airy initial data and independent reference values with python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def lower(value, places):
    scaled = value * 10**places
    n = scaled.floor().unique_fmpz()
    if n is None or not n < scaled < n + 1:
        raise ArithmeticError("ambiguous adjacent decimals")
    return n


def initial():
    # Derive the constants from gamma values, without the Airy functions.
    c = arb(3).root(3)
    a = 1 / (c*c*(arb(2)/3).gamma())
    b = 1 / (c*(arb(1)/3).gamma())
    for factor in (arb(1), arb(3).sqrt()):
        yield " ".join(f"{lower(factor*v, 1040)}e-1040" for v in (a, b))


def fixtures():
    values = ["-32", "-20.25", "-12", "-6.5", "-3.125", "-1", "-0.25",
              "-1e-70", "0", "1e-70", "0.5", "1", "3.125", "8", "16", "32"]
    for zero in (arb.airy_ai_zero(1), arb.airy_bi_zero(1)):
        n = lower(zero, 110)
        values += [f"{n}e-110", f"{n+1}e-110"]
    for text in values:
        places = 590 if text == "32" else 220
        x = arb(text)
        row = [text]
        for value in (x.airy_ai(), x.airy_bi()):
            n = lower(value, places)
            row += [f"{n}e-{places}", f"{n+1}e-{places}"]
        yield " ".join(row)


if __name__ == "__main__":
    ctx.dps = 1150
    root = Path("crates/numkit")
    (root / "src/math/airy_constants.txt").write_text("\n".join(initial()) + "\n")
    (root / "tests/airy.txt").write_text("\n".join(fixtures()) + "\n")
    hard = lower(arb.airy_ai_zero(1), 1100)
    (root / "tests/airy_root.txt").write_text(f"{hard}e-1100\n")
