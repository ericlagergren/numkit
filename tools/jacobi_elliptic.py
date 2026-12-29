"""Independent Jacobi theta ratios using python-flint 0.9.0."""

from pathlib import Path

from flint import acb, ctx


def values(u, m):
    if m == 0:
        return u.sin(), u.cos(), acb(1)
    if m == 1:
        return u.tanh(), 1 / u.cosh(), 1 / u.cosh()
    k = acb.elliptic_k(m)
    tau = acb(0, 1) * acb.elliptic_k(1 - m) / k
    _, a, b, c = acb(0).modular_theta(tau)
    # python-flint includes the factor of pi in the theta argument.
    t1, t2, t3, t4 = (u / (2 * k)).modular_theta(tau)
    return b * t1 / (a * t4), c * t2 / (a * t4), c * t3 / (b * t4)


def generate():
    ctx.dps = 360
    for args in [
        ("1", "0.5"),
        ("0.25", "0.875"),
        ("-0.75", "0.375"),
        ("2", "0.125"),
        ("-4", "0.75"),
        ("8", "0.5"),
        ("-8", "0.9999999999999999"),
        ("8", "1"),
        ("-8", "0"),
        ("-6.25", "1e-85"),
        ("1e-40", "0.25"),
        ("-100.25", "0.75"),
        ("1e50", "0.5"),
        ("1e30", "0"),
        ("-20", "1"),
        ("9", "0." + "9" * 100),
        # Adjacent arguments straddling 9K(1/2) and 10K(1/2).
        ("16.68667209571234726590465312475734041595838", "0.5"),
        ("16.68667209571234726590465312475734041595839", "0.5"),
        ("18.54074677301371918433850347195260046217598", "0.5"),
        ("18.54074677301371918433850347195260046217599", "0.5"),
        # Adjacent decimal arguments around K(1/2) and 2K(1/2).
        ("1.85407467730137191843385034719526004621759", "0.5"),
        ("1.85407467730137191843385034719526004621760", "0.5"),
        ("3.70814935460274383686770069439052009243519", "0.5"),
        ("3.70814935460274383686770069439052009243520", "0.5"),
    ]:
        u, m = map(acb, args)
        row = list(args)
        sn, cn, dn = values(u, m)
        if abs(u) <= 1 and not acb.elliptic_f(sn.asin(), m).overlaps(u):
            raise ArithmeticError("amplitude check", *args)
        for value in (sn, cn, dn):
            if value == 1:
                row += ["1", "1"]
                continue
            scaled = value.real * 10**200
            k = scaled.floor().unique_fmpz()
            if not value.imag.is_zero() or k is None or not k < scaled < k + 1:
                raise ArithmeticError(*args)
            row += [f"{k}e-200", f"{k+1}e-200"]
        yield " ".join(row)


if __name__ == "__main__":
    path = Path("crates/numkit/tests/jacobi_elliptic.txt")
    path.write_text("\n".join(generate()) + "\n")
