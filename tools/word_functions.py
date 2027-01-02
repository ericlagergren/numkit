"""Emit directed cases for the IEEE 754-2019 functions of the native words.

Use the libmpfr6 ABI (MPFR 4.2) and the decimal rounding of transcendental.py.
Each row holds the precision, the operation, its operands, the distinct
rounded results with their libmpdec conditions, and for every rounding mode
the index of its result. The committed file has every second case. With --full
the same families get more inputs.
"""

import ctypes as c
import decimal as d
import random
import sys

from mpmath import mp

from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal

mp.dps = 400
# Growth over 2^31 periods exceeds the default exponent range.
for name in ("mpfr_set_emin", "mpfr_set_emax"):
    if getattr(lib, name)(c.c_long((1 if name.endswith("x") else -1) * 2**60)):
        raise ArithmeticError(name)
d.setcontext(d.Context(prec=400, Emin=-9999999, Emax=9999999))
FORMATS = [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]
FULL = "--full" in sys.argv
rows = 0


class Float:
    """An MPFR number that frees its storage."""

    def __init__(self, bits=2048):
        self.raw = Real()
        lib.mpfr_init2(c.byref(self.raw), bits)
        self.ref = c.byref(self.raw)

    def __del__(self):
        lib.mpfr_clear(self.ref)


def load(value, direction):
    z = Float()
    set_decimal(z.raw, value, direction)
    return z


def decimal(z, direction):
    """Round outwards to 400 digits."""
    if not lib.mpfr_number_p(z.ref):
        raise ArithmeticError("nonfinite MPFR result")
    raw = c.create_string_buffer(410)
    exponent = c.c_long()
    lib.mpfr_get_str(raw, c.byref(exponent), 10, 400, z.ref, direction)
    return d.Decimal(f"{raw.value.decode()}E{exponent.value - 400}")


def evaluate(op, args, inputs, direction):
    z = Float()
    getattr(lib, "mpfr_" + op)(z.ref, *(x.ref for x in inputs), direction)
    return decimal(z, direction)


def rational(op, x, n):
    """A rational result, or one directly above or below a rational number."""
    with d.localcontext(prec=6000) as ctx:
        ctx.clear_flags()
        if op != "compound":
            return None
        # Far from x = 1 the smaller term only decides the side.
        if x.adjusted() > 300:
            z = x**n if n > 0 else 1 / x**-n
            return z.next_plus() if n > 0 else z.next_minus()
        if x.adjusted() < -1000:
            z = d.Decimal(1)
            return z.next_plus() if (x > 0) == (n > 0) else z.next_minus()
        if abs(n) > 200:
            return None
        z = (1 + x) ** abs(n)
        if ctx.flags[d.Inexact]:
            return None
        if n > 0:
            return z
        z = 1 / z
        return None if ctx.flags[d.Inexact] else z


def powers(ctx, op, x, n):
    """Roots and compound growth, with an integer as the second operand."""
    x = d.Decimal(x)
    z = rational(op, x, n)
    if z is not None:
        return emit(ctx, op, (x, n), z, z)
    name, count = {
        "root": ("mpfr_rootn_ui", c.c_ulong(n)),
        "rroot": ("mpfr_rootn_si", c.c_long(-n)),
        "compound": ("mpfr_compound_si", c.c_long(n)),
    }[op]
    ends = []
    for direction in (DOWN, UP):
        for side in (DOWN, UP):
            y, z = load(x, side), Float()
            getattr(lib, name)(z.ref, y.ref, count, direction)
            ends.append(decimal(z, direction))
    emit(ctx, op, (x, n), min(ends), max(ends))


def vector(ctx, op, *args):
    """Evaluate every corner of the input box, rounding outwards."""
    boxes = [[]]
    for x in args:
        boxes = [b + [load(x, r)] for b in boxes for r in (DOWN, UP)]
    lo = min(evaluate(op, args, b, DOWN) for b in boxes)
    hi = max(evaluate(op, args, b, UP) for b in boxes)
    if lo == hi:
        # Remove conversion padding from exact dyadic results.
        lo = hi = lo.normalize()
    elif op.startswith("exp") or op.endswith("pi"):
        # The answer approaches these values but never equals them here,
        # since the inputs that give exact results are not in the vectors.
        limits = {d.Decimal(s) for s in ("0.25", "0.5", "0.75", "1")}
        if {lo.copy_abs(), hi.copy_abs()} & limits:
            lo = hi = lo if hi.copy_abs() in limits else hi
    emit(ctx, op, args, lo, hi)


def emit(ctx, op, args, lo, hi):
    """Print one row if both bounds round alike in every mode."""
    global rows
    rows += 1
    if not FULL and rows % 2:
        return
    results, choices = [], ""
    for mode in modes:
        a, b = finish(ctx, mode, lo), finish(ctx, mode, hi)
        if a != b:
            raise ArithmeticError((ctx.prec, op, args, mode, a, b))
        if a not in results:
            results.append(a)
        choices += str(results.index(a))
    print(ctx.prec, op, *args, *results, choices)


def close(factor, p):
    """A p-digit integer whose product with the factor lies unusually close
    to a number of p + 1 digits, from the continued fraction of the factor."""
    best = None
    for shift in (0, 1):
        x = mp.mpf(factor) * mp.mpf(10) ** shift
        (a, b), (u, v) = (1, 0), (int(x), 1)
        while v < 10**p and u < 10 ** (p + 1):
            best = max(best or 0, v)
            x = 1 / (x - int(x))
            (a, b), (u, v) = (u, v), (int(x) * u + a, int(x) * v + b)
    return best


def inverse(f, y, p):
    """The two p-digit neighbors of f(y), which map next to y."""
    with d.localcontext(prec=p) as ctx:
        x = f(mp.mpf(str(y)))
        out = []
        for mode in (d.ROUND_FLOOR, d.ROUND_CEILING):
            ctx.rounding = mode
            out.append(+d.Decimal(mp.nstr(x, 200)))
        return out


def boundaries(p, rng, count):
    """Midpoints and representable numbers in [0.1, 1)."""
    for i in range(count):
        n = rng.randrange(10 ** (p - 1), 10**p)
        yield d.Decimal((0, tuple(map(int, f"{n}{5 * (i % 2)}")), -p - 1))


def shifted(ctx, rng):
    """Exponentials and logarithms with base two and ten."""
    p, emax = ctx.prec, ctx.Emax
    ln2, ln10 = mp.ln(2), mp.ln(10)
    random_inputs = 200 if FULL else 3
    tiny = d.Decimal((0, (1,), 2 - emax - p))
    small = [
        d.Decimal(s) for s in ("0.125", "3.7e-5", "-2.1e-11", "4e-17", "-6e-24")
    ] + [-3 * d.Decimal(10) ** -p, tiny, -7 * tiny]
    for op in ("exp10", "exp2m1", "exp10m1", "log2p1", "log10p1"):
        ten = "10" in op
        values = list(small)
        scale = ln10 if ten else ln2
        if op.startswith("exp"):
            top = emax + 1 if ten else (emax + 1) / 0.30103
            with d.localcontext(prec=p):
                top = +d.Decimal(top)
                values += [top.next_minus(), top + d.Decimal("0.5"), -top - d.Decimal("0.5"), 1 - top]
                values += [d.Decimal(s) for s in ("1.5", "-2.25", "23.7", "-31.3")]
                values += [d.Decimal(-p) - d.Decimal("0.5"), 1 + d.Decimal(10) ** (1 - p)]
                values += [-top - p + 2 + d.Decimal("0.25")]
            back = {
                "exp10": lambda y: mp.log10(y),
                "exp2m1": lambda y: mp.log(1 + y, 2),
                "exp10m1": lambda y: mp.log10(1 + y),
            }[op]
        else:
            with d.localcontext(prec=p):
                values += [d.Decimal(s) for s in ("2", "-0.9375", "1234.5", "1e6")]
                values += [-1 + 3 * d.Decimal(10) ** -p, d.Decimal(f"9.75e{emax}")]
                values += [d.Decimal((0, (1,), p + 9)), d.Decimal(2**20)]
            scale = 1 / scale
            base = 10 if ten else 2
            back = lambda y, base=base: mp.mpf(base) ** y - 1
        for y in boundaries(p, rng, 60 if FULL else 2):
            values += inverse(back, y, p)
        if op != "exp10":
            # The linear term alone decides these, at any small exponent.
            m = close(scale, p)
            values += [d.Decimal((0, tuple(map(int, str(m))), e)) for e in (-3 * p, -p - 40)]
        for _ in range(random_inputs):
            n = rng.randrange(1, 10**p)
            values.append(d.Decimal((0, tuple(map(int, str(n))), rng.randrange(-p - 20, 2 - p))))
        for x in dict.fromkeys(values):
            # Integer powers of ten are exact in decimal but not in binary.
            # The Rust tests round them as strings of digits.
            if not op.startswith("exp10") or x != x.to_integral_value():
                vector(ctx, op, x)


def distances(p):
    """Offsets from a zero, a pole or the end of a domain."""
    return [d.Decimal(s) for s in ("0.0072", "-3.1e-12", "6e-18")] + [
        d.Decimal(10) ** (1 - p), -3 * d.Decimal(10) ** -p, 7 * d.Decimal(10) ** (-p // 2)
    ]


def half_turns(ctx, rng):
    """Tangent and inverse functions measured in half turns."""
    p, emax = ctx.prec, ctx.Emax
    tiny = d.Decimal((0, (1,), 2 - emax - p))
    count = 60 if FULL else 2

    def fit(x):
        with d.localcontext(prec=p):
            return +x

    def random_word(low, high):
        n = rng.randrange(1, 10**p)
        return d.Decimal((0, tuple(map(int, str(n))), rng.randrange(low, high) - len(str(n))))

    for op in ("tanpi", "asinpi", "acospi", "atanpi"):
        values = [d.Decimal(s) for s in ("0.3", "-0.7", "-2e-5", "3.7e-17", "-6e-24")]
        values += [tiny, -9 * tiny]
        values += [fit(-abs(x) if i % 2 else x) for i, x in enumerate(distances(p))]
        if op == "tanpi":
            anchors = ("0.25", "0.5", "-1", "1.5", "2.75", "1024")
            values += [fit(d.Decimal(n) + x) for n in anchors for x in distances(p)[1:]]
            back = lambda y: mp.atan(y) / mp.pi
        elif op == "atanpi":
            values += [fit(1 + x) for x in distances(p)]
            values += [d.Decimal("9.7e5"), d.Decimal(f"-3e{p}"), d.Decimal(f"8e{emax}")]
            back = lambda y: mp.tan(mp.pi * y / 2)
        else:
            values += [d.Decimal("0.5"), d.Decimal("-0.5")]
            values += [fit(s * (1 - abs(x))) for x in distances(p) for s in (1, -1)]
            values = [x for x in values if x.copy_abs() < 1]
            back = (lambda y: mp.sinpi(y / 2)) if op == "asinpi" else mp.cospi
        for y in boundaries(p, rng, count):
            values += inverse(back, y, p)
        if op != "acospi":
            m = close(mp.pi if op == "tanpi" else 1 / mp.pi, p)
            values += [d.Decimal((0, tuple(map(int, str(m))), e)) for e in (-3 * p, -p - 40)]
        values += [random_word(-p - 6, 3 if op in ("tanpi", "atanpi") else 1) for _ in range(count)]
        for x in dict.fromkeys(values):
            # Multiples of a quarter are tested without the oracle.
            if op != "tanpi" or 4 * x != (4 * x).to_integral_value():
                vector(ctx, op, x)

    pairs = [("1", "3"), ("-2", "7"), ("5", "-4"), ("-1", "-1e9"), ("1", "-2e-30")]
    pairs += [("3e-20", "7"), ("-1e-90", "3"), (tiny, "7"), (tiny, d.Decimal(f"3e{emax}"))]
    pairs += [(d.Decimal(f"7e{emax}"), -tiny), (tiny, -1), (1, tiny)]
    pairs += [(d.Decimal(f"7e{-p - 1}"), "-9"), (d.Decimal(f"2e{p + 1}"), "9")]
    for x in distances(p):
        pairs += [(fit(3 + x), d.Decimal(3)), (d.Decimal(-3), fit(-3 + x))]
    for _ in range(4 * count):
        s, t = (rng.choice((1, -1)) for _ in range(2))
        pairs.append((s * random_word(-9, 9), t * random_word(-9, 9)))
        pairs.append((s * random_word(-p - 9, 9), t * random_word(-9, p + 9)))
    for y, x in dict.fromkeys(pairs):
        vector(ctx, "atan2pi", d.Decimal(y), d.Decimal(x))


def roots(ctx, rng):
    """Irrational roots and their reciprocals, and compound growth."""
    p, emax = ctx.prec, ctx.Emax
    tiny = d.Decimal((0, (1,), 2 - emax - p))
    top = d.Decimal(f"7e{emax}")
    ulp = d.Decimal(10) ** (1 - p)
    count = 40 if FULL else 1

    def draw(low, high):
        n = rng.randrange(1, 10**p)
        return d.Decimal((0, tuple(map(int, str(n))), rng.randrange(low, high) - len(str(n))))

    for op in ("root", "rroot"):
        values = [("2", 2), ("-3", 3), ("10", 7), ("0.9", 1024), ("-7e-9", 4294967295)]
        values += [(top, 2), (top, 3), (tiny * 3, 4), (-tiny * 7, 5), (3, 10**6 + 3)]
        # The root of 1 + nu lies next to 1 + u, by about (n - 1) u^2 / 2.
        # Here that is a midpoint, or the middle of a midpoint and a number.
        values += [(1 + ulp, 2), (1 - ulp / 10, 2), (1 + 3 * ulp, 2), (1 + 5 * ulp, 10)]
        values += [(1 + 2 * ulp, 4), (1 - ulp / 5, 4), (1 + ulp, 4294967294)]
        for y in boundaries(p, rng, 2 * count):
            n = rng.choice((2, 3, 5, 6, 13))
            back = lambda y: y ** (n if op == "root" else -n)
            values += [(x, n) for x in inverse(back, y, p)]
        for _ in range(3 * count):
            values.append((draw(-p - 9, p + 9), rng.randrange(2, 60)))
            values.append((draw(-emax // 2, emax // 2), rng.randrange(2, 10**5)))
        for x, n in values:
            powers(ctx, op, x, n)

    values = [("0.05", 12), ("0.0125", 360), ("-0.3", 7), ("0.1", 3), ("0.25", -9), ("1e-8", 10**8)]
    values += [("-0.5", -20), ("1", 2**31 - 1), ("-0.5", 2**31 - 1), ("3e-9", -(2**31))]
    values += [("7", -1), ("-0.75", -3), (top, 2), (top, -1), (top, 1), (tiny, 9), (-tiny, -9)]
    # Midpoints, their neighbors, and corrections of every length.
    values += [(ulp / 2, 1), (ulp / 4, 2), (-ulp / 20, 1), (-ulp / 40, 2), (ulp / 4, -2)]
    values += [(ulp / 1000, 500), (-ulp / 10000, 499), (ulp / 10**10, 2 * 10**9)]
    for e in (20, 41, 90, 95, 120, 170, 279, 280, 281, 600, 5000):
        for m, n in (("1", 2), ("2", -2), ("5", -1), ("3", 1), ("1.5", 3), ("7", -4)):
            if (FULL or n != -4 and e in (41, 95, 280, 5000)) and e * abs(n) < emax:
                values.append((d.Decimal(f"{m}e{e}"), n))
    for y in boundaries(p, rng, 2 * count):
        n = rng.choice((2, 3, 5, 12, 360, -1, -2, -7, -120))
        scale = rng.choice((1, 10, 1000))
        if n < 0:
            back = lambda y: y ** (mp.mpf(1) / n) - 1
        else:
            back = lambda y: (scale * y) ** (mp.mpf(1) / n) - 1
        values += [(x, n) for x in inverse(back, y, p)]
    for _ in range(3 * count):
        values.append((draw(-p - 9, 0), rng.randrange(-400, 400)))
        values.append((-draw(-p // 2, 0), rng.randrange(-(2**31), 2**31)))
        values.append((draw(0, emax // 9), rng.randrange(-9, 9)))
    for x, n in values:
        if n != 0:
            powers(ctx, "compound", x, n)


def cases():
    global rows
    for i, (p, emax) in enumerate(FORMATS):
        rows = i  # Neighboring formats keep opposite halves.
        ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        shifted(ctx, random.Random(p))
        half_turns(ctx, random.Random(p + 1))
        roots(ctx, random.Random(p + 2))


if __name__ == "__main__":
    cases()
