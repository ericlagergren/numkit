"""Compare functions with decimal, or with series evaluated in decimal."""
import decimal as d
import math
import random
import unittest
from fractions import Fraction

import numkit_py as nk


SIGNALS = tuple(d.getcontext().flags)
MODES = (
    d.ROUND_CEILING, d.ROUND_FLOOR, d.ROUND_UP, d.ROUND_DOWN,
    d.ROUND_HALF_UP, d.ROUND_HALF_DOWN, d.ROUND_HALF_EVEN, d.ROUND_05UP,
)
EDGES = tuple(d.Decimal(s) for s in (
    "0", "-0", "0E+7", "-0.000", "1", "-1", "1.00", "10", "100", "0.001", "4", "2.25", "-2", "3",
    "1E-9", "-1E-9", "1E+9", "1E+20", "-1E+20", "1E-40", "16E+7",
    "Infinity", "-Infinity", "NaN", "-NaN123", "sNaN", "-sNaN45", "NaN12345678901234567890",
))


def N(x):
    return nk.Decimal(d.Decimal(x))


def outcome(f, *args):
    try:
        x = f(*args)
    except ArithmeticError as e:
        return type(e)
    return (x.to_decimal() if isinstance(x, nk.Decimal) else x).as_tuple()


def random_context(rng, wide=False):
    wide = wide or rng.random() < 0.5
    return d.Context(
        prec=rng.choice((1, 2, 5, 16, 28, 40, 80)),
        Emin=-999999 if wide else -rng.randrange(20),
        Emax=999999 if wide else rng.randrange(20),
        rounding=rng.choice(MODES), clamp=rng.randrange(2),
        traps=[s for s in SIGNALS if rng.random() < 0.1],
    )


def random_decimal(rng, low, high):
    digits = tuple(rng.randrange(10) for _ in range(rng.choice((1, 3, 12, 30))))
    return d.Decimal((rng.randrange(2), digits, rng.randrange(low, high) - len(digits)))


class Shared(unittest.TestCase):
    """Functions that decimal also defines."""

    def check(self, ctx, name, *args):
        quiet = ctx.copy()
        quiet.traps = dict.fromkeys(SIGNALS, False)
        if getattr(quiet, name)(*args).copy_abs() == d.Decimal((0, (1,), ctx.Emin)):
            # Python misses some subnormals that round to the least normal
            # number, such as exp(-0.00001) with a single digit and Emin 0.
            return
        expected = outcome(getattr(ctx, name), *args)
        native = nk.Context(ctx)
        native.clear_flags()
        values = [N(x) for x in args]
        self.assertEqual(outcome(getattr(native, name), *values), expected, (name, args, ctx))
        self.assertEqual(native.flags, dict(ctx.flags), (name, args, ctx))
        native.clear_flags()
        self.assertEqual(outcome(getattr(values[0], name), *values[1:], native), expected)
        self.assertEqual(native.flags, dict(ctx.flags))

    def test_unary(self):
        rng = random.Random(446)
        cases = list(EDGES)
        cases += [random_decimal(rng, -6, 4) for _ in range(900)]
        cases += [d.Decimal(1) + random_decimal(rng, -20, 0) for _ in range(150)]
        for x in cases:
            for name in ("sqrt", "exp", "ln", "log10"):
                ctx = random_context(rng)
                self.check(ctx, name, x)

    def test_fma(self):
        rng = random.Random(447)
        for _ in range(3000):
            args = [rng.choice(EDGES) if rng.random() < 0.2 else random_decimal(rng, -20, 20)
                    for _ in range(3)]
            self.check(random_context(rng), "fma", *args)
        x = nk.Context(d.Context(prec=2)).fma(3, d.Decimal("0.5"), N("0.25"))
        self.assertEqual(str(x), "1.8")

    def test_method_context(self):
        with nk.localcontext(prec=3) as ctx:
            self.assertEqual(str(N(2).sqrt()), "1.41")
            self.assertTrue(ctx.flags[d.Inexact])
            ctx.clear_flags()
            other = nk.Context(d.Context(prec=5))
            self.assertEqual(str(N(2).sqrt(other)), "1.4142")
            self.assertEqual(str(N(2).sqrt(context=other)), "1.4142")
            self.assertFalse(any(ctx.flags.values()))
            self.assertTrue(other.flags[d.Inexact])
            self.assertEqual(str(N(3).fma(5, d.Decimal("0.25"))), "15.2")
        for bad in (d.Context(), 3):
            with self.assertRaises(TypeError):
                N(2).sqrt(bad)
        for bad in (0.5, Fraction(1, 2), "1"):
            with self.assertRaises(TypeError):
                N(2).fma(bad, 1)


class Reference:
    """Textbook evaluation with guard digits in Python's decimal module."""

    def __init__(self, prec):
        self.ctx = d.Context(prec=prec, Emin=d.MIN_EMIN, Emax=d.MAX_EMAX,
                             traps=[d.InvalidOperation, d.DivisionByZero])
        self.eps = d.Decimal((0, (1,), -2 * prec))
        with d.localcontext(self.ctx):
            self.pi = 4 * self.atan(d.Decimal(1))
            self.ln2 = d.Decimal(2).ln()

    def series(self, x, power, n):
        """Sum alternating terms x^n/n! from the given first one."""
        total, limit = d.Decimal(0), self.eps * abs(power)
        while abs(power) > limit:
            total += power
            n += 2
            power *= -x * x / (n * (n - 1))
        return total

    def atan(self, x):
        for _ in range(6):
            x = x / (1 + (1 + x * x).sqrt())
        total, power, n = d.Decimal(0), x, 1
        while abs(power) > self.eps * abs(x):
            total += power / n
            power *= -x * x
            n += 2
        return 64 * total

    def sin(self, x):
        x = x.remainder_near(2 * self.pi)
        return self.series(x, x, 1)

    def cos(self, x):
        x = x.remainder_near(2 * self.pi)
        return self.series(x, d.Decimal(1), 0)

    def tan(self, x):
        return self.sin(x) / self.cos(x)

    def asin(self, x):
        return self.atan(x / (1 - x * x).sqrt())

    def acos(self, x):
        return self.pi / 2 - self.asin(x)

    def cbrt(self, x):
        return ((x.copy_abs().ln() / 3).exp()).copy_sign(x)

    def exp2(self, x):
        return (x * self.ln2).exp()

    def expm1(self, x):
        return x.exp() - 1

    def log2(self, x):
        return x.ln() / self.ln2

    def log1p(self, x):
        return (1 + x).ln()

    def sinh(self, x):
        return (x.exp() - (-x).exp()) / 2

    def cosh(self, x):
        return (x.exp() + (-x).exp()) / 2

    def tanh(self, x):
        return self.sinh(x) / self.cosh(x)

    def asinh(self, x):
        y = x.copy_abs()
        return (y + (y * y + 1).sqrt()).ln().copy_sign(x)

    def acosh(self, x):
        return (x + (x * x - 1).sqrt()).ln()

    def atanh(self, x):
        return ((1 + x) / (1 - x)).ln() / 2

    def atan2(self, y, x):
        z = self.atan(y / x)
        return z if x > 0 else z + self.pi.copy_sign(y)


DOMAIN = {
    "asin": lambda x: abs(x) < 1, "acos": lambda x: abs(x) < 1, "atanh": lambda x: abs(x) < 1,
    "log2": lambda x: x > 0, "log1p": lambda x: x > -1, "acosh": lambda x: x > 1,
}
UNARY = ("cbrt", "exp2", "expm1", "log2", "log1p", "sin", "cos", "tan", "asin", "acos", "atan",
         "sinh", "cosh", "tanh", "asinh", "acosh", "atanh")


class Extended(unittest.TestCase):
    """Functions that decimal does not define round in the context's direction."""

    @classmethod
    def setUpClass(cls):
        cls.reference = Reference(170)

    def check(self, ctx, name, *args):
        # The guard digits leave no doubt about an irrational result.
        ctx.traps = dict.fromkeys(SIGNALS, False)
        native = nk.Context(ctx)
        with d.localcontext(self.reference.ctx):
            exact = getattr(self.reference, name)(*args)
            if name == "cbrt" and round(exact, 50) ** 3 == args[0]:
                return
        expected = ctx.plus(exact)
        result = getattr(native, name)(*map(N, args))
        self.assertEqual(result.to_decimal(), expected, (name, args, ctx))
        for signal in (d.Inexact, d.Overflow, d.Underflow, d.Subnormal):
            self.assertEqual(native.flags[signal], ctx.flags[signal], (name, args, ctx))
        # The same call with a trap reports the condition as an exception.
        native = nk.Context(d.Context(prec=ctx.prec, traps=[d.Inexact]))
        with self.assertRaises(d.Inexact, msg=(name, args)):
            getattr(native, name)(*map(N, args))

    def test_unary(self):
        rng = random.Random(448)
        for name in UNARY:
            for _ in range(60):
                x = random_decimal(rng, -12, 3) + d.Decimal("1E-13")
                while not x or not DOMAIN.get(name, bool)(x):
                    x = abs(random_decimal(rng, -12, 2)) + d.Decimal("1E-13")
                self.check(random_context(rng), name, x)

    def test_atan2(self):
        rng = random.Random(449)
        for _ in range(150):
            y, x = (random_decimal(rng, -9, 9) + d.Decimal("1E-13") for _ in range(2))
            self.check(random_context(rng), "atan2", y, x)

    def test_hypot(self):
        rng = random.Random(450)
        for _ in range(300):
            ctx = random_context(rng)
            ctx.traps = dict.fromkeys(SIGNALS, False)
            x, y = random_decimal(rng, -9, 9), random_decimal(rng, -9, 9)
            if rng.random() < 0.1:
                y = d.Decimal(0)
            wide = d.Context(prec=400, traps=[d.Inexact])
            total = wide.add(wide.multiply(x, x), wide.multiply(y, y))
            # Truncate the root far below the last digit. A sticky digit
            # keeps an inexact root off every representable value and tie.
            n = int(wide.scaleb(total, 240))
            root = math.isqrt(n)
            exact = d.Decimal((0, tuple(map(int, str(10 * root + (root * root != n)))), -121))
            expected = ctx.plus(exact)
            native = nk.Context(ctx)
            self.assertEqual(native.hypot(N(x), N(y)).to_decimal(), expected, (ctx, x, y))

    def test_pi(self):
        for prec in (1, 5, 28, 100):
            for mode in MODES:
                ctx = d.Context(prec=prec, rounding=mode)
                native = nk.Context(ctx)
                self.assertEqual(native.pi().to_decimal(), ctx.plus(self.reference.pi))
                self.assertTrue(native.flags[d.Inexact])

    def test_exact_results(self):
        ctx = nk.Context(d.Context(traps=[d.Inexact]))
        for name, x, want in (
            ("cbrt", -27, -3), ("cbrt", d.Decimal("0.008"), d.Decimal("0.2")), ("exp2", 10, 1024),
            ("exp2", -3, d.Decimal("0.125")), ("log2", 1024, 10), ("log2", d.Decimal("0.125"), -3),
            ("sin", 0, 0), ("cos", 0, 1), ("acos", 1, 0), ("expm1", 0, 0), ("acosh", 1, 0),
        ):
            self.assertEqual(getattr(ctx, name)(x), want, name)
        self.assertEqual(ctx.hypot(3, 4), 5)

    def test_special_values(self):
        # Compare domains and limits with the math module.
        ctx = nk.Context(d.Context())
        names = [n for n in UNARY if hasattr(math, n)]
        for name in names + ["atan2", "hypot"]:
            for x in (0.0, -0.0, 1.0, -1.0, 2.0, -2.0, math.inf, -math.inf, math.nan):
                for args in ((x,),) if name in UNARY else ((x, 1.0), (1.0, x), (x, -math.inf)):
                    native = [N(a) for a in args]
                    try:
                        want = getattr(math, name)(*args)
                    except ValueError:
                        if args[0] == 0.0 and name == "log2":
                            # Like ln and log10 in decimal, without a signal.
                            self.assertEqual(ctx.log2(native[0]), -math.inf)
                            continue
                        with self.assertRaises((d.InvalidOperation, d.DivisionByZero)):
                            getattr(ctx, name)(*native)
                        continue
                    result = getattr(ctx, name)(*native)
                    if math.isnan(want):
                        self.assertNotEqual(result, result)
                    else:
                        self.assertEqual(math.copysign(1, float(result)), math.copysign(1, want))
                        self.assertTrue(math.isclose(float(result), want, rel_tol=1e-14),
                                        (name, args, result))
                with self.assertRaises(d.InvalidOperation):
                    args = [N("sNaN")] * (1 if name in UNARY else 2)
                    getattr(ctx, name)(*args)

    def test_hostile_exponents(self):
        ctx = nk.Context(d.Context(prec=20, Emin=d.MIN_EMIN, Emax=d.MAX_EMAX, traps=[]))
        huge, tiny = N("1E+999999999999999999"), N("-1E-999999999999999999")
        for name in ("sin", "cos", "tan"):
            with self.assertRaises(OverflowError):
                getattr(ctx, name)(huge)
        for name in ("sqrt", "cbrt", "log10", "log2", "ln", "atan", "asinh", "acosh", "tanh"):
            self.assertGreater(getattr(ctx, name)(huge), 0)
        for name in ("exp", "expm1", "exp2", "sinh", "cosh"):
            self.assertEqual(getattr(ctx, name)(huge), math.inf)
        for name in ("sin", "tan", "asin", "atan", "sinh", "tanh", "asinh", "atanh", "expm1",
                     "log1p", "cbrt"):
            self.assertLess(getattr(ctx, name)(tiny), 0)
        self.assertEqual(ctx.hypot(huge, tiny), huge)
        self.assertEqual(ctx.fma(huge, tiny, 1), 0)

    def test_past_one_hundred_thousand_digits(self):
        # The last digits come from Arb.
        ctx = nk.Context(d.Context(prec=100_001))
        for f, tail in ((ctx.exp, "917568736631"), (ctx.ln, "876968592738"),
                        (ctx.sin, "080626343008")):
            x = f(2)
            self.assertEqual(len(x.to_decimal().as_tuple().digits), 100_001)
            self.assertEqual(str(x)[-12:], tail)


if __name__ == "__main__":
    unittest.main()
