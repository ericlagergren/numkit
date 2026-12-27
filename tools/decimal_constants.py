"""Enclose each constant between adjacent decimals with python-flint 0.9.0."""

from pathlib import Path

from flint import arb, ctx

PLACES = 300


def generate():
    ctx.dps = PLACES + 40
    values = {
        "ln_2": arb.const_log2(),
        "ln_10": arb.const_log10(),
        "sqrt_2": arb(2).sqrt(),
        "golden_ratio": (1 + arb(5).sqrt()) / 2,
        "tau": arb.pi() * 2,
        "frac_pi_2": arb.pi() / 2,
        "frac_pi_4": arb.pi() / 4,
        "euler_gamma": arb.const_euler(),
        "catalan": arb.const_catalan(),
        "apery": arb(3).zeta(),
    }
    for name, x in values.items():
        scaled = x * 10**PLACES
        n = scaled.floor().unique_fmpz()
        if n is None or not n < scaled < n + 1:
            raise ArithmeticError(name)
        yield f"{name} {n}e-{PLACES} {n + 1}e-{PLACES}\n"


if __name__ == "__main__":
    path = Path("crates/numkit/tests/math_constants.txt")
    path.write_text("".join(generate()))
