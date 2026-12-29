"""Independent positive Ai enclosures via Arb and MPFR (python-flint 0.9.0, gmpy2 2.3.2)."""

from pathlib import Path

import gmpy2 as g
from flint import arb, ctx


def scale(x):
    return (2*x*x.sqrt()/3).exp()


def bracket(v, digits, mpfr):
    e = int((v.log()/arb(10).log()).floor().unique_fmpz()) + 1 - digits
    y = v * arb(10)**(-e)
    n = y.floor().unique_fmpz()
    if n is None or not n < y < n + 1:
        raise ArithmeticError("ambiguous Airy reference")
    if mpfr is not None and not int(n) < mpfr * g.mpfr(10)**(-e) < int(n+1):
        raise ArithmeticError("MPFR disagreement")
    return f"{n}e{e}", f"{n+1}e{e}"


def cases():
    for text in [
        "0", "1e-65", "1", "9", "31.99999999999999999999", "32",
        "32.00000000000000000001", "33", "64", "96", "1000", "1e6",
        "1e120",
    ]:
        x = arb(text)
        ai = x.airy_ai()
        digits = 550 if text == "96" else 230
        # MPFR's direct power series is expensive at the largest points.
        with g.context(precision=2700):
            plain = scaled = None
            if x <= 96:
                a = g.mpfr(text)
                plain = g.ai(a)
                scaled = plain * g.exp(2*a*g.sqrt(a)/3)
            row = [text]
            if x > 10**12:
                row += ["-", "-"]
            else:
                row += bracket(ai, digits, plain)
            row += bracket(ai * scale(x), digits, scaled)
            yield " ".join(row)


def hard():
    # Newton locates a neighborhood. Only the two final Arb inequalities
    # are needed to prove the bracket around a scaled value of 1/10.
    t = arb(1)/10
    x = arb(63)
    for _ in range(12):
        y = x.airy_ai()
        derivative = x.airy_ai(1) + x.sqrt()*y
        x = (x - (y - t/scale(x))/derivative).mid()
    n = (x * 10**1100).floor().unique_fmpz()
    a = arb(n)/10**1100
    b = arb(n+1)/10**1100
    assert a.airy_ai()*scale(a) > t > b.airy_ai()*scale(b)
    return f"{n}e-1100"


if __name__ == "__main__":
    ctx.dps = 1320
    root = Path("crates/numkit/tests")
    (root / "airy_positive.txt").write_text("\n".join(cases()) + "\n")
    (root / "airy_scaled_hard.txt").write_text(hard() + "\n")
