"""Measured positive-axis log gamma and gamma via python-flint 0.9."""

from flint import arb, ctx


def minimum():
    l, r = arb(1), arb(2)
    for _ in range(550):
        m = (l + r) / 2
        d = m.digamma()
        if d < 0:
            l = m
        elif d > 0:
            r = m
        else:
            raise ArithmeticError("uncertain digamma sign")
    assert l.digamma() < 0 < r.digamma()
    return l.union(r)


def cases():
    yield "0.03125", "0.125"
    yield "0.875", "1.125"
    yield "1.25", "1.461632"
    yield "1.461632", "1.461633"
    yield "1.461633", "1.5"
    yield "1.625", "2.125"
    yield "0.5", "1.75"
    yield "1.4", "4.5"
    yield "2.125", "8.5"
    yield "7.125", "12.25"


def image(f, left, right, root):
    x, y = f(left), f(right)
    lo = x.min(y)
    if left < root < right:
        lo = f(root)
    else:
        assert right < root or root < left
    hi = x.max(y)
    a = (lo * 10**135).lower().floor().unique_fmpz()
    b = (hi * 10**135).upper().ceil().unique_fmpz()
    return f"{int(a)}e-135", f"{int(b)}e-135"


if __name__ == "__main__":
    ctx.dps = 400
    root = minimum()
    for a, b in cases():
        args = arb(a), arb(b), root
        print(a, b, *image(arb.lgamma, *args), *image(arb.gamma, *args))
