"""Strict outward brackets beyond historical limits, python-flint 0.9.0."""

from pathlib import Path

from flint import acb, arb, ctx
from jacobi_elliptic import values
from weierstrass_p import reference


def cases():
    half, one = acb("0.5"), acb(1)
    yield "K", 520, acb.elliptic_k(half)
    yield "E", 520, acb.elliptic_e(half)
    yield "Pi", 520, acb.elliptic_pi(half, half)
    yield "F", 140, acb.elliptic_f(half, half)
    yield "Einc", 140, acb.elliptic_e_inc(half, half)
    yield "Piinc", 140, acb.elliptic_pi_inc(half, half, half)
    for name, value in zip(("sn", "cn", "dn"), values(one, half)):
        yield name, 140, value
    yield "wp", 140, reference(one, acb(3), one)
    for s, x in [(65, "1"), (128, "-1"), (67, "0.875"), (3, "-2"), (4, "-2")]:
        value = arb(s).zeta() if x == "1" else arb(x).polylog(s)
        yield f"Li{s}/{x}", 150, acb(value)


def generate():
    ctx.dps = 760
    for name, digits, value in cases():
        places = digits + 32
        t = value.real * 10**places
        k = t.floor().unique_fmpz()
        if not value.imag.contains(0) or k is None or not k < t < k + 1:
            raise ArithmeticError(name, value)
        yield f"{name} {digits} {k}e-{places} {k+1}e-{places}"


if __name__ == "__main__":
    Path("crates/numkit/tests/special_precision.txt").write_text(
        "\n".join(generate()) + "\n"
    )
