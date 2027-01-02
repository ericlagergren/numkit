"""Generate real Hurwitz zeta intervals with python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def generate():
    ctx.dps = 360
    root = "0.30272182859836637473946142122360373761044974"
    assert arb("0.5").zeta(arb(root + "8")) > 0 > arb("0.5").zeta(arb(root + "9"))
    for order, shift in [
        ("2", "1"), ("2", "0.5"), ("3", "1.25"), ("5", "0.125"),
        ("16", "30.375"), ("64", "1000"), ("8", "1e-8"),
        ("1.5", "0.75"), ("3.125", "4.25"), ("0.5", "1"),
        ("0.5", "0.125"), ("0.125", "9.125"), ("1e-7", "0.5"),
        ("0.99999999999999999999999999", "1.75"),
        ("1.00000000000000000000000001", "1.75"),
        ("0." + "9" * 80, "1.75"), ("1." + "0" * 79 + "1", "1.75"),
        ("0.5", root + "8"), ("0.5", root + "9"),
    ]:
        value = arb(order).zeta(arb(shift))
        places = 175 - int(value.abs_upper().log_base(10).floor().unique_fmpz())
        scaled = value * 10**places
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(order, shift)
        yield f"{order} {shift} {n}e-{places} {n + 1}e-{places}"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/hurwitz_zeta.txt")
    path.write_text("\n".join(generate()) + "\n")
