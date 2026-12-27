"""Directed MPFR digamma checks at exact dyadic inputs."""

import decimal as d

from log_gamma import bounds
from transcendental import finish, modes


def cases():
    yield from map(d.Decimal, (
        "-127.125", "-12.5", "-2.75", "-0.5", "-0.03125",
        "0.125", "0.5", "1", "1.5", "2", "10", "100.5", "1e400",
    ))
    with d.localcontext(prec=1200):
        yield -(d.Decimal("1e400") + d.Decimal("0.125"))
        for k in (-8, -1, 0):
            for sign in (-1, 1):
                yield k + sign * d.Decimal(2) ** -520
        # Opposite sides of zeros of psi on two branches.
        for left, right in [("-0.75", "-0.25"), ("1", "2")]:
            a, b = d.Decimal(left), d.Decimal(right)
            for _ in range(310):
                mid = (a + b) / 2
                lo, hi, _ = bounds(mid, derivative=True)
                if hi < 0:
                    a = mid
                else:
                    assert lo > 0
                    b = mid
            yield a
            yield b


if __name__ == "__main__":
    for value in cases():
        lo, hi, _ = bounds(value, derivative=True)
        ref = d.Context(prec=130).create_decimal(lo)
        for p in (7, 34, 100):
            cx = d.Context(prec=p)
            for mode in modes:
                assert finish(cx, mode, lo) == finish(cx, mode, hi) == finish(cx, mode, ref)
        print(value, ref)
