"""Negative Airy enclosures with python-flint 0.9.0, mpmath 1.3.0 and gmpy2 2.3.2."""

import gmpy2 as g
from flint import arb, ctx
from mpmath import mp


def arguments():
    yield from [
        "-31.99999999999999999999", "-32", "-32.00000000000000000001",
        "-33", "-96", "-256", "-67108864", "-1e120",
    ]
    mp.dps = 120
    # mpmath proposes the pair. Arb checks both sides independently.
    for zero, evaluate in [
        (mp.airyaizero(120), arb.airy_ai),
        (mp.airybizero(120), arb.airy_bi),
    ]:
        n = int(mp.floor(zero * 10**90))
        a, b = f"{n}e-90", f"{n+1}e-90"
        assert evaluate(arb(a)) * evaluate(arb(b)) < 0
        yield a
        yield b


def bracket(y, digits, mpfr=None):
    e = int(y.abs_upper().log_base(10).mid().floor().unique_fmpz()) + 1 - digits
    scaled = y * arb(10)**(-e)
    k = scaled.floor().unique_fmpz()
    if k is None or not k < scaled < k + 1:
        raise ArithmeticError("unresolved Arb Airy value")
    if mpfr is not None and not int(k) < mpfr * g.mpfr(10)**(-e) < int(k+1):
        raise ArithmeticError("MPFR disagreement")
    return f"{k}e{e}", f"{k+1}e{e}"


def generate():
    ctx.dps = 1400
    for text in arguments():
        x = arb(text)
        digits = 550 if text == "-256" else 200
        with g.context(precision=3000):
            ai = g.ai(g.mpfr(text)) if x >= -256 else None
            print(text, *bracket(x.airy_ai(), digits, ai), *bracket(x.airy_bi(), digits))


if __name__ == "__main__":
    generate()
