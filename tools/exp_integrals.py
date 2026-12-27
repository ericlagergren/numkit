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
    for n, x in [
        (0, "1e-60"), (0, "0.75"), (0, "128"),
        (1, "1e-100"), (1, "1"), (1, "128"), (2, "1e-100"), (2, "0.5"),
        (3, "0.015625"), (4, "3"), (8, "12.5"), (16, "0.75"), (32, "72"),
        (64, "1e-100"), (64, "1"), (64, "128"),
    ]:
        yield str(n), x, arb(x).expint(n)


def generate():
    ctx.dps = 540
    for name, text, value in cases():
        places = 340 if text in ("-128", "128") else 240
        scaled = value * 10**places
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(name, text)
        yield f"{name} {text} {n}e-{places} {n+1}e-{places}"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/exp_integrals.txt")
    path.write_text("\n".join(generate()) + "\n")
