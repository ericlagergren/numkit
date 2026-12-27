"""Enclose the three incomplete Legendre integrals with python-flint 0.9.0."""

from pathlib import Path

from flint import acb, ctx


def generate():
    ctx.dps = 340
    for args in [
        ("1", "1", "1"),
        ("-1", "-1", "-1"),
        ("1", "0.5", "-0.25"),
        ("-0.875", "0.9999999999999999", "-1"),
        ("0.75", "0.25", "0.375"),
        ("-0.6", "-0.375", "0.125"),
        ("0.5", "0.125", "0.25"),
        ("0.25", "-0.75", "0.375"),
        ("-0.125", "1", "-1"),
        ("1e-40", "-0.5", "0.25"),
        ("0.375", "1e-60", "-1e-60"),
    ]:
        phi, m, n = map(acb, args)
        row = list(args)
        for value in (
            acb.elliptic_f(phi, m),
            acb.elliptic_e_inc(phi, m),
            acb.elliptic_pi_inc(n, phi, m),
        ):
            scaled = value.real * 10**230
            k = scaled.floor().unique_fmpz()
            if not value.imag.is_zero() or k is None or not k < scaled < k + 1:
                raise ArithmeticError(*args)
            row += [f"{k}e-230", f"{k+1}e-230"]
        yield " ".join(row)


if __name__ == "__main__":
    path = Path("crates/numkit/tests/elliptic_incomplete.txt")
    path.write_text("\n".join(generate()) + "\n")
