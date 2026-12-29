"""Strict decimal grid cuts for AlgebraicReal, using python-flint 0.9.0."""

from flint.types._gr import gr_complex_qqbar_ctx, gr_real_qqbar_ctx


def cases(real):
    def root(a, d):
        return real(a) ** (real(1) / d)

    for d in range(2, 33):
        yield "root", d, 0, root(2, d)
    for d, k in [(2, -3), (3, -2), (7, 3), (16, 5), (32, 3)]:
        yield "power", d, k, root(2, d) ** k
    for d in [3, 5, 16, 32]:
        x = root(2, d)
        yield "image", d, 0, x * x + x - 1
    yield "surd", 0, 0, real(5) / 7 - 3 * root(8, 2) / 4
    yield "biquadratic", 0, 0, root(2, 2) + root(3, 2)
    field = gr_complex_qqbar_ctx.new()
    i = field.i()
    for d, e in [(2, 3), (3, 5), (4, 8)]:
        x, y = root(2, d), root(3, e)
        yield "add", d, e, x + y
        yield "sub", d, e, x - y
        yield "mul", d, e, x * y
        yield "div", d, e, x / y
        z, w = field(x) + i * field(y), 2 - 3 * i
        for op, value in [("mul", z * w), ("div", z / w)]:
            yield op + "_re", d, e, real(field.real(value))
            yield op + "_im", d, e, real(field.imag(value))


if __name__ == "__main__":
    real = gr_real_qqbar_ctx.new()
    for op, d, e, x in cases(real):
        places = 920 if op == "root" and d in (2, 32) else 70
        scaled = x * real(10) ** places
        lo = real.floor(scaled)
        if real.cmp(lo, scaled) >= 0 or real.cmp(scaled, lo + 1) >= 0:
            raise ValueError((op, d, e))
        print(op, d, e, places, repr(lo))
