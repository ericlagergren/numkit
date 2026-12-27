"""Enclose the Weierstrass function via Acb periods, python-flint 0.9.0."""

from pathlib import Path

from flint import acb, acb_poly, arb, ctx


def reference(x, a, b):
    if a == 3 and abs(b) == 1:
        # Singular discriminant. The cubic has a repeated root.
        u = x * acb("1.5").sqrt()
        if b == 1:
            return acb("1.5") / u.sin()**2 - acb("0.5")
        return acb("1.5") / u.sinh()**2 + acb("0.5")
    roots = acb_poly([-b, -a, 0, 4]).roots(tol=arb("1e-315"), maxprec=8192)
    real = all(r.imag.contains(0) for r in roots)
    e1, e2, e3 = sorted(
        roots, key=lambda r: float(r.real if real else r.imag), reverse=True
    )
    m = (e2 - e3) / (e1 - e3)
    k = acb.elliptic_k(m)
    tau = acb(0, 1) * acb.elliptic_k(1 - m) / k
    period = 2 * k / (e1 - e3).sqrt()
    # Check the lattice and scaling before evaluating the independent kernel.
    g2, g3 = tau.elliptic_invariants()
    if not (g2 / period**4).overlaps(a) or not (g3 / period**6).overlaps(b):
        raise ArithmeticError("invariants", a, b)
    return (x / period).elliptic_p(tau) / period**2


def generate():
    ctx.dps = 375
    for args in [
        ("1", "4", "0"),
        ("-1", "-4", "0"),
        ("1", "0", "4"),
        ("1", "0", "-4"),
        ("1", "4", "4"),
        ("1", "-4", "-4"),
        ("-0.75", "4", "-1"),
        ("0.375", "12", "0.125"),
        ("-0.25", "128", "-1024"),
        ("8", "0.0009765625", "0"),
        ("1", "3", "1"),
        ("-0.625", "3", "-1"),
        ("0.5", "3", "1.00000000000000000001"),
        ("0.5", "3", "0.99999999999999999999"),
        ("1e-30", "-4", "0.25"),
        ("1e-30", "0", "4"),
        ("1", "1.25", "-1.75"),
    ]:
        value = reference(*map(acb, args))
        scaled = value.real * 10**190
        k = scaled.floor().unique_fmpz()
        if not value.imag.contains(0) or k is None or not k < scaled < k + 1:
            raise ArithmeticError(*args)
        yield " ".join([*args, f"{k}e-190", f"{k+1}e-190"])


if __name__ == "__main__":
    path = Path("crates/numkit/tests/weierstrass_p.txt")
    path.write_text("\n".join(generate()) + "\n")
