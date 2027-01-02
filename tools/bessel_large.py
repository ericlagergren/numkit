"""Print strict scalar Bessel brackets using python-flint 0.9.0 and mpmath 1.3.0."""
from flint import arb, ctx
from mpmath import mp


def rows():
    # mode group, function, order, argument, requested precision
    # Initial scalar failures in the standalone MPFR tj0, ty0 and ty1 suites.
    tj0 = "255.249511726200580596056466387011596452794037759304046630859375"
    yield "all", "j", 0, tj0, 33
    yield "all", "j", 0, "255.25", 40
    for n in [0, 1]:
        yield "all", "y", n, "96", 39
    for kind, n, text in [
        ("j", 0, "64.0001"), ("i", 1, "64.0001"),
        ("y", 1, "64.0001"), ("k", 0, "64.0001"),
        ("j", -3, "-255.24999999999999"), ("y", -1, "255.25"),
    ]:
        yield "directed", kind, n, text, 34
    for kind, n, text, digits in [
        ("j", 256, "928", 512), ("i", 0, "928", 512),
        ("y", 64, "672", 256), ("k", 0, "336", 256),
    ]:
        yield "nearest", kind, n, text, digits
    yield "all", "j", 0, "70000", 48
    yield "nearest", "j", 0, "70000", 1050
    yield "nearest", "j", 0, "929", 900
    for kind in ["j", "y"]:
        for order in ([3, 1, -3] if kind == "j" else [0, 1, -3]):
            yield "directed", kind, order, "70000", 48
    yield "directed", "j", 1, "-70000", 48
    yield "directed", "j", -1, "-70000", 48
    for kind, n, start, p in [("j", 256, 928, 512), ("y", 64, 672, 256)]:
        yield "nearest", kind, n, f"{start}.01", p
        yield "directed", kind, -n, f"{start - 1}.99", 34
        # Adjacent decimal arguments enclosing a zero just above the transition.
        z = arb(start) + (arb("0.5") if kind == "j" else arb("1.5"))
        for _ in range(11):
            y = evaluate(kind, n, z)
            derivative = (evaluate(kind, n-1, z) - evaluate(kind, n+1, z)) / 2
            z = (z - y / derivative).mid()
        for places in (80, 550 if kind == "j" else 400):
            lower = int((z * arb(10)**places).floor().unique_fmpz())
            a, b = f"{lower}e-{places}", f"{lower+1}e-{places}"
            assert evaluate(kind, n, a) * evaluate(kind, n, b) < 0
            if places == 80:
                yield "directed", kind, n, a, 34
                yield "directed", kind, n, b, 34
            else:
                yield "nearest" if kind == "j" else "limit", kind, n, a, p
    # mpmath only proposes adjacent inputs. Arb verifies the sign changes.
    mp.dps = 100
    for kind, n, zero in [
        ("j", 0, mp.besseljzero(0, 81)),
        ("y", 1, mp.besselyzero(1, 31)),
    ]:
        lower = int(zero * 10**80)
        a, b = f"{lower}e-80", f"{lower+1}e-80"
        assert evaluate(kind, n, a) * evaluate(kind, n, b) < 0
        yield "directed", kind, n, a, 34
        yield "directed", kind, n, b, 34


def evaluate(kind, n, text):
    return getattr(arb(text), "bessel_" + kind)(n)


def generate():
    ctx.dps = 1400
    for group, kind, n, text, digits in rows():
        if group == "limit":
            print(group, kind, n, text, digits, "-", "-")
            continue
        y = evaluate(kind, n, text)
        exponent = int(y.abs_upper().log_base(10).mid().floor().unique_fmpz())
        scale = digits + 24 - exponent
        scaled = y * arb(10)**scale
        k = scaled.floor().unique_fmpz()
        if k is None or not k < scaled < k + 1:
            raise ArithmeticError(kind, n, text)
        print(group, kind, n, text, digits, f"{k}e{-scale}", f"{k+1}e{-scale}")


if __name__ == "__main__":
    generate()
