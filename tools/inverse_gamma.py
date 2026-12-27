"""Bracket inverse regularized gamma values with python-flint 0.9.0."""
from decimal import Decimal, localcontext

from flint import arb, ctx


def bracket(side, shape, probability):
    a, t = arb(shape), arb(probability)

    def below(x):
        arg = arb(str(x))
        if side == "P":
            residual = arg.gamma_lower(a, regularized=1) - t
        else:
            residual = t - arg.gamma_upper(a, regularized=1)
        if residual < 0:
            return True
        if residual > 0:
            return False
        raise ArithmeticError(f"unresolved comparison at {x}")

    # First locate the decimal decade, including quantiles close to zero.
    left, right = -1, 1
    while not below(Decimal(1).scaleb(left)):
        left *= 2
    while below(Decimal(1).scaleb(right)):
        right *= 2
    while right - left > 1:
        middle = (left + right) // 2
        if below(Decimal(1).scaleb(middle)):
            left = middle
        else:
            right = middle

    lo, hi = Decimal(1).scaleb(left), Decimal(1).scaleb(right)
    for _ in range(296):
        mid = (lo + hi) / 2
        if below(mid):
            lo = mid
        else:
            hi = mid
    if not below(lo) or below(hi) or not (lo < hi):
        raise ArithmeticError("invalid quantile bracket")
    return lo, hi


def cases():
    for shape, probabilities in [
        ("0.125", ["0.46", "1e-90"]),
        ("0.5", ["0.125", "1e-1000"]),
        ("1", ["0.25", "1e-40"]),
        ("2.5", ["0.5", "0.08", "1e-90"]),
        ("17", ["0.35", "1e-40"]),
        ("100.5", ["0.03"]),
    ]:
        for t in probabilities:
            for side in ("P", "Q"):
                yield side, shape, t
    yield "P", "0.000001", "0.5"
    yield "Q", "1e-30", "2e-30"


if __name__ == "__main__":
    ctx.prec = 1024
    with localcontext(prec=96):
        for case in cases():
            print(*case, *bracket(*case))
