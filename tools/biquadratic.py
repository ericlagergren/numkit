"""Exact FLINT qqbar witnesses. Run with python-flint 0.9.0."""

from random import Random

from flint.types._gr import gr_real_qqbar_ctx


def generate():
    real = gr_real_qqbar_ctx.new()
    scale = real(10) ** 48
    rng = Random(435)
    for d, e in [(2, 3), (3, 6), (10, 15), (123, 1789)]:
        u = real(d).sqrt()
        v = real(e).sqrt()

        def value(a, b, c, f):
            return real(a) + u * b + v * c + u * v * f

        count = 0
        while count < 12:
            x = [rng.randrange(-20, 21) for _ in range(4)]
            y = [rng.randrange(-20, 21) for _ in range(4)]
            a = value(*x)
            b = value(*y)
            if b.is_zero():
                continue
            bounds = []
            for z in (a + b, a - b, a * b, a / b):
                scaled = z * scale
                lower = real.floor(scaled)
                if real.cmp(lower, scaled) >= 0 or real.cmp(scaled, lower + 1) >= 0:
                    break
                bounds.append(repr(lower))
            if len(bounds) == 4:
                yield d, e, *x, *y, real.cmp(a, b), *bounds
                count += 1


if __name__ == "__main__":
    for row in generate():
        print(*row)
