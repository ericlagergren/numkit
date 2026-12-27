"""Independent Dirichlet L values from python-flint 0.9.0."""

from pathlib import Path

from flint import acb, acb_series, arb, ctx, dirichlet_char


def generate():
    ctx.dps = 650
    chi = dirichlet_char(4, 3)
    for s in ("-256", "-54", "-6", "-4", "-2", "-1", "0"):
        value = acb(s).dirichlet_l(chi)
        k = (value.real * 2).unique_fmpz()
        if not value.imag.contains(0) or k is None:
            raise ArithmeticError(s)
        yield f"{s} {k*5}e-1 {k*5}e-1"
    ctx.dps = 300
    for s in (
        "1e-100", "1e-15", "0.125", "0.5", "0.99999999999999999999",
        "1", "1.00000000000000000001", "1.75", "2", "3", "4",
        "12.75", "20", "47.5", "100", "215", "300",
    ):
        value = acb(s).dirichlet_l(chi)
        scaled = value.real * 10**220
        k = scaled.floor().unique_fmpz()
        if not value.imag.contains(0) or k is None or not k < scaled < k + 1:
            raise ArithmeticError(s)
        yield f"{s} {k}e-220 {k+1}e-220"


def near_midpoint():
    """Find a 280-digit input with beta(s) just below 0.75."""
    ctx.dps = 320
    chi = dirichlet_char(4, 3)
    s = acb("0.8")
    for _ in range(10):
        f = acb_series([s, 1], 2).dirichlet_l(chi)
        s = acb((s - (f[0] - acb("0.75")) / f[1]).real.mid())
    k = (s.real * 10**280).floor().unique_fmpz()
    text = f"{k}e-280"
    residual = acb(text).dirichlet_l(chi) - acb("0.75")
    if not residual.imag.contains(0) or not arb("-1e-280") < residual.real < 0:
        raise ArithmeticError(text)
    return text


if __name__ == "__main__":
    path = Path("crates/numkit/tests/dirichlet_beta.txt")
    path.write_text("\n".join(generate()) + "\n")
    path.with_name("dirichlet_beta_hard.txt").write_text(near_midpoint() + "\n")
