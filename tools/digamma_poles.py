"""Directed GNU MPFR + libmpdec checks for Context::digamma near poles.

Run python3 -B tools/digamma_poles.py > crates/numkit/tests/digamma_poles.txt.
"""

import decimal as d

from transcendental import finish, modes
from word_digamma import bounds


def cases():
    # For p = 2 the pole shortcut needs adjusted(d) < -50.
    # 1/8 puts the leading term exactly on a rounding midpoint.
    for e in (-49, -50, -51):
        for sign in (-1, 1):
            h = d.Decimal(sign * 8).scaleb(e)
            for k in (0, 1):
                yield 2, 52, h - k
    for sign in (-1, 1):
        for k in (0, 17):
            # A carry across the last finite decade can change overflow.
            yield 2, 50, d.Decimal(sign).scaleb(-51) - k
            # The open-cell test at e = -51 admits six coefficient
            # digits. Seven need the general enclosure.
            for mantissa in ("3.14159", "3.141593"):
                yield 2, 52, sign * d.Decimal(mantissa).scaleb(-51) - k
        # Here the correction can actually cross a reciprocal boundary.
        offset = (1 + d.Decimal("1e-60")).scaleb(-51)
        yield 2, 52, sign * offset
        yield 2, 52, sign * offset - 1
    # Subnormal and signed-zero checks outside the near-pole branch.
    for source in ("1.4616", "1.4617", "1.461", "1.4625"):
        yield 4, 0, d.Decimal(source)


if __name__ == "__main__":
    with d.localcontext(prec=200):
        for p, limit, x in cases():
            ctx = d.Context(prec=p, Emin=-limit, Emax=limit, clamp=1, traps=[])
            lo, hi = bounds(str(x))
            fields = []
            for mode in modes:
                a, b = (finish(ctx, mode, y) for y in (lo, hi))
                if a != b:
                    raise ArithmeticError((x, mode, a, b))
                fields.append(a)
            print(p, limit, x, *fields)
