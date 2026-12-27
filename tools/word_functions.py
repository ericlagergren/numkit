"""Emit directed cases for the IEEE 754-2019 functions of the native words.

Use the libmpfr6 ABI (MPFR 4.2) and the decimal rounding of transcendental.py.
Each row holds the precision, the operation, its operands, the distinct
rounded results with their libmpdec conditions, and for every rounding mode
the index of its result. With --full the same families get more inputs.
"""

import ctypes as c
import decimal as d
import random
import sys

from mpmath import mp

from transcendental import DOWN, UP, Real, finish, lib, modes, set_decimal

mp.dps = 400
d.setcontext(d.Context(prec=400, Emin=-9999999, Emax=9999999))
FORMATS = [(7, 96), (16, 384), (25, 1536), (34, 6144), (70, 1572864)]
FULL = "--full" in sys.argv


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
    elif op.startswith("exp") and 1 in (lo.copy_abs(), hi.copy_abs()):
        # A power is one only at zero, and a shifted power never reaches -1.
        # Neither endpoint of magnitude one belongs to the answer.
        lo = hi = lo if hi.copy_abs() == 1 else hi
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


def cases():
    for p, emax in FORMATS:
        ctx = d.Context(prec=p, Emin=1 - emax, Emax=emax, clamp=1, traps=[])
        shifted(ctx, random.Random(p))


if __name__ == "__main__":
    cases()
