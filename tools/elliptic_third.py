"""Strict real brackets for complete Pi, generated with python-flint 0.9.0."""

from flint import acb, ctx


def bracket(n, m, places):
    """Require the entire reference enclosure to fit between adjacent units."""
    with ctx.workdps(places + 800):
        z = acb.elliptic_pi(acb(n), acb(m))
        if not z.imag.contains(0):
            raise ArithmeticError(z)
        x = z.real * 10**places
        k = x.floor().unique_fmpz()
        if k is None or not k < x < k + 1:
            raise ArithmeticError((n, m, z))
        return f"{k}e-{places}", f"{k + 1}e-{places}"


if __name__ == "__main__":
    almost = "0." + "9" * 90
    for characteristic, parameter in [
        ("0", "0.4"), ("0.2", "0.5"), ("-1", "-4"), ("0.9", "0.9"),
        ("0.999", "-3"), ("-1000", "0.99"), ("0.75", "0"),
        ("-3.5", "0.125"), ("-1e-90", "1e-42"), ("1e-37", "-1.25"),
        ("0.95", "0.99999"), ("0.99999", "0.95"),
        (almost, "-9.7"), ("0.3", almost), (almost, almost),
        ("-1e200", "-1e120"), ("-1e200", "0.8"), ("0.375", "-1e200"),
        ("0.37", "-0.625"),
    ]:
        print(characteristic, parameter, *bracket(characteristic, parameter, 540))
