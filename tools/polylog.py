"""Generate real polylogarithm reference intervals with python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx


def generate():
    ctx.dps = 500
    for s, text in [
        (1, "-1e100"), (1, "-0.875"), (1, "0.75"), (1, "0.9999999999999999999"),
        (2, "-1e100"), (2, "-5"), (2, "-1.0000000000001"), (2, "-1"),
        (2, "-0.75"), (2, "1e-60"), (2, "0.5"), (2, "0.75000000001"),
        (2, "0.9999999999999999999999999999"), (2, "1"),
        (3, "-1"), (3, "-0.95"), (3, "0.125"), (3, "0.8"), (3, "0.9999999"),
        (3, "1"), (4, "0.99"), (7, "-0.75"), (12, "0.9"), (32, "-0.875"),
        (64, "-1"), (64, "-1e-50"), (64, "0.75"), (64, "0.875"), (64, "1"),
    ]:
        # Arb's real polylog routine excludes x = 1. Use zeta there.
        value = arb(s).zeta() if text == "1" else arb(text).polylog(s)
        places = 205
        scaled = value * 10**places
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(s, text, value.rel_accuracy_bits())
        yield f"{s} {text} {n}e-{places} {n+1}e-{places}"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/polylog.txt")
    path.write_text("\n".join(generate()) + "\n")
