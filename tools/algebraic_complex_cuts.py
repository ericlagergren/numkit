"""Project complex FLINT qqbar results into rational witnesses (python-flint 0.9.0)."""

from fractions import Fraction

from flint.types._gr import gr_complex_qqbar_ctx, gr_real_qqbar_ctx


def cases(field):
    i = field.i()
    a, b, c, d = (field.sqrt(n) for n in (2, 3, 5, 7))
    values = {
        "rad": a + b * i,
        "other": c - d * i,
        "cubic": field(2) ** (field(1) / 3) + b * i,
        "shift": a + i,
        "den": 1 + i * field(5) ** (field(1) / 3),
        "swap": b + a * i,
        "turn": -b + a * i,
        "equal": a + b * i,
        "bar": a - b * i,
        "real": c,
        "imag": -c * i,
        "upper": field.sqrt(1 + i),
        "lower": field.sqrt(1 - i),
        "unit": field(-1) ** (field(1) / 3),
    }
    for name in ("rad", "cubic", "den", "upper", "lower", "unit"):
        z = values[name]
        yield "conj", name, "-", field.conj(z)
        yield "norm", name, "-", z * field.conj(z)
    for lhs, rhs in (
        ("rad", "other"),
        ("cubic", "other"),
        ("shift", "den"),
        ("rad", "swap"),
        ("rad", "turn"),
        ("rad", "equal"),
        ("rad", "bar"),
        ("cubic", "real"),
        ("cubic", "imag"),
        ("unit", "unit"),
        ("upper", "upper"),
        ("upper", "lower"),
    ):
        z, w = values[lhs], values[rhs]
        yield "add", lhs, rhs, z + w
        yield "sub", lhs, rhs, z - w
        yield "mul", lhs, rhs, z * w
        # The general quotient of the two quartic pairs can exceed degree 32.
        if (lhs, rhs) != ("upper", "lower"):
            yield "div", lhs, rhs, z / w


def witness(real, x):
    try:
        q = Fraction(repr(x))
    except ValueError:
        scaled = x * real(10) ** 80
        lo = real.floor(scaled)
        if real.cmp(lo, scaled) >= 0 or real.cmp(scaled, lo + 1) >= 0:
            raise ValueError(repr(x))
        return repr(lo)
    if real.cmp(x, real(q.numerator) / q.denominator):
        raise ValueError(repr(x))
    return f"{q.numerator}/{q.denominator}"


if __name__ == "__main__":
    field = gr_complex_qqbar_ctx.new()
    real = gr_real_qqbar_ctx.new()
    for op, lhs, rhs, z in cases(field):
        re = witness(real, real(field.real(z)))
        im = witness(real, real(field.imag(z)))
        if op == "norm":
            if im != "0/1":
                raise ValueError(im)
            im = "-"
        print(op, lhs, rhs, re, im)
