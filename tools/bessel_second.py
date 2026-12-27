"""Independent integer-order Y and K enclosures using python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def generate():
    ctx.dps = 560
    root = (
        "0.893576966279167521584887102058338241225146861930014487069228945"
        "110126188620995846847698085521234154708"
    )
    assert arb(root + "3").bessel_y(0) < 0 < arb(root + "4").bessel_y(0)
    for n, text in [
        (0, "1e-1000"), (0, "0.125"), (0, root + "3"), (0, root + "4"),
        (0, "1"), (0, "64"), (1, "1e-1000"), (1, "1.25"),
        (1, "2.19714132603101703514903356269896627305301833150033419"),
        (1, "64"), (2, "2"), (3, "0.8"), (7, "12.75"), (16, "0.25"),
        (20, "31.5"), (32, "7"), (64, "1e-1000"), (64, "64"),
        (-1, "1.5"), (-13, "8.25"), (-20, "11.75"),
    ]:
        # Tiny K_n lies just below a terminating leading coefficient.
        ctx.dps = 2250 if text == "1e-1000" else 560
        x = arb(text)
        row = [str(n), text]
        for value in (x.bessel_y(n), x.bessel_k(n)):
            places = (2020 if text == "1e-1000" and n and value > 0 else 320) - int(value.abs_upper().log_base(10).mid().floor().unique_fmpz())
            scaled = value * arb(10)**places
            k = scaled.floor().unique_fmpz()
            if k is None or not k < scaled < k + 1:
                raise ArithmeticError(n, text)
            row += [f"{k}e{-places}", f"{k+1}e{-places}"]
        yield " ".join(row)


if __name__ == "__main__":
    path = Path("crates/numkit/tests/bessel_second.txt")
    path.write_text("\n".join(generate()) + "\n")
