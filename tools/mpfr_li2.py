"""Generate standalone Li₂ brackets with python-flint 0.9.0."""

from flint import acb, arb, ctx


def generate():
    ctx.prec = 320
    for e in (332192, 332193, 2**62 - 1):
        for k in (-3, -2, 2, 3):
            x = arb(k) * arb(2)**(e - 2)
            magnitude = -acb(x).polylog(2).real
            shift = int(magnitude.log_base(2).floor().unique_fmpz()) + 1 - 144
            scaled = magnitude * arb(2)**(-shift)
            half = (2 * scaled).floor().unique_fmpz()
            if half is None or not half < 2 * scaled < half + 1:
                raise ArithmeticError(e, k)
            yield f'    {{{e}L, {k}, "{half // 2}", {shift}, {half % 2}}},'


if __name__ == "__main__":
    print("\n".join(generate()))
