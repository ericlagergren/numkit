"""Reproduce the negative Gamma stationary brackets with python-flint 0.9."""

from argparse import ArgumentParser

from flint import arb, ctx


def bracket(n, places):
    """Bracket the unique zero of psi on (-n, 1-n) by exact grid points."""
    scale = 10**places
    a = -n * scale + scale // 10
    b = (1 - n) * scale - scale // 10
    slope = lambda k: (arb(k) / scale).digamma()
    assert slope(a) < 0 < slope(b)
    while b - a > 1:
        m = (a + b) // 2
        y = slope(m)
        if y < 0:
            a = m
        else:
            assert y > 0
            b = m
    assert slope(a) < 0 < slope(b)
    return a


def generate(roots):
    for n in range(1, 65):
        if roots:
            print(f"{bracket(n, 50)}e-50")
            continue
        a = bracket(n, 108)
        x = arb(a).union(arb(a + 1)) / 10**108
        y = x.gamma()
        assert (y < 0) if n % 2 else (y > 0)
        e = int(abs(y).log_base(10).floor().unique_fmpz()) - 90
        raw = y / arb(10)**e
        low = int(raw.lower().floor().unique_fmpz())
        high = int(raw.upper().ceil().unique_fmpz())
        assert low + 1 == high
        print(f"{low}e{e} {high}e{e}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--roots", action="store_true")
    ctx.dps = 148
    generate(parser.parse_args().roots)
