"""Compare operators and contexts with Python's decimal and fractions modules."""
import asyncio
import contextvars
import copy
import decimal as d
import math
import numbers
import operator
import pickle
import random
import sys
import threading
import unittest
from fractions import Fraction

import numkit_py as nk


MODES = (
    d.ROUND_CEILING, d.ROUND_FLOOR, d.ROUND_UP, d.ROUND_DOWN,
    d.ROUND_HALF_UP, d.ROUND_HALF_DOWN, d.ROUND_HALF_EVEN, d.ROUND_05UP,
)
SIGNALS = tuple(d.getcontext().flags)
EDGES = tuple(d.Decimal(s) for s in (
    "0", "-0", "0E+7", "-0.000", "0E-30", "1", "-1", "1.00", "10", "2", "-2", "3", "0.5",
    "-7.25", "9.99", "1E-9", "-1E-9", "1E+9", "9.99E+6", "1E-15", "123456789012345678901",
    "Infinity", "-Infinity", "NaN", "-NaN123", "sNaN", "-sNaN45", "NaN12345678901234567890",
))
BINARY = (operator.add, operator.sub, operator.mul, operator.truediv,
          operator.floordiv, operator.mod, divmod)
ORDERING = (operator.lt, operator.le, operator.gt, operator.ge)
COMPARISONS = (operator.eq, operator.ne) + ORDERING


def N(x):
    """Import a value or a literal exactly."""
    return nk.Decimal(d.Decimal(x))


def plain(x):
    """Convert results to values that compare by representation."""
    if isinstance(x, tuple):
        return tuple(plain(y) for y in x)
    if isinstance(x, nk.Decimal):
        x = x.to_decimal()
    if isinstance(x, nk.Rational):
        x = x.to_fraction()
    if isinstance(x, d.Decimal):
        return ("Decimal", x.as_tuple())
    if isinstance(x, float):
        return ("float", repr(x))
    return (type(x).__name__, x)


def outcome(f, *args):
    try:
        return plain(f(*args))
    except (ArithmeticError, TypeError, ValueError) as e:
        # Both modules define the same public signal classes.
        return type(e)


def random_context(rng):
    small = rng.random() < 0.6
    return d.Context(
        prec=rng.choice((1, 2, 3, 7, 16, 28, 45)),
        Emin=-rng.randrange(20) if small else -999999,
        Emax=rng.randrange(20) if small else 999999,
        rounding=rng.choice(MODES), clamp=rng.randrange(2),
        traps=[s for s in SIGNALS if rng.random() < 0.15],
    )


def random_decimal(rng, scale=25):
    if rng.random() < 0.2:
        return rng.choice(EDGES)
    count = rng.choice((1, 2, 5, 17, 40, 60))
    digits = tuple(rng.randrange(10) for _ in range(rng.randrange(1, count + 1)))
    return d.Decimal((rng.randrange(2), digits, rng.randrange(-scale, scale)))


class Contextual(unittest.TestCase):
    """Run each case in fresh ambient contexts."""

    def setUp(self):
        self.saved = d.getcontext(), nk.getcontext()
        self.use(d.Context())

    def tearDown(self):
        d.setcontext(self.saved[0])
        nk.setcontext(self.saved[1])

    def use(self, ctx):
        """Install equal contexts in both modules."""
        d.setcontext(ctx.copy())
        nk.setcontext(nk.Context(ctx))

    def check(self, f, *args, native=None):
        """Compare values, exceptions and flags of one operation."""
        native = tuple(N(x) if isinstance(x, d.Decimal) else x for x in args) \
            if native is None else native
        expected = outcome(f, *args)
        self.assertEqual(outcome(f, *native), expected, (f, args, d.getcontext()))
        self.assertEqual(nk.getcontext().flags, dict(d.getcontext().flags),
                         (f, args, d.getcontext()))
        return expected


class DecimalOperators(Contextual):
    def test_binary_edges(self):
        for ctx in (
            d.Context(), d.Context(traps=[]),
            d.Context(prec=3, Emin=-5, Emax=5, clamp=1, traps=[]),
            d.Context(prec=2, Emin=0, Emax=3, rounding=d.ROUND_FLOOR, traps=[d.Clamped]),
        ):
            self.use(ctx)
            for f in BINARY:
                for a in EDGES:
                    for b in EDGES:
                        self.check(f, a, b)

    def test_binary_random(self):
        rng = random.Random(435)
        for _ in range(6000):
            self.use(random_context(rng))
            self.check(rng.choice(BINARY), random_decimal(rng), random_decimal(rng))

    def test_mixed_operands(self):
        rng = random.Random(436)
        ints = (0, 1, -1, 7, -10, True, 10**25, -(10**80) + 1)
        for _ in range(3000):
            self.use(random_context(rng))
            f, a = rng.choice(BINARY), random_decimal(rng)
            n = rng.choice(ints)
            self.check(f, a, n)
            self.check(f, n, a)
            b = random_decimal(rng)
            self.check(f, a, b, native=(N(a), b))
            self.check(f, a, b, native=(a, N(b)))
            # The result is always a numkit value.
            nk.setcontext(nk.Context(d.Context(traps=[])))
            result = f(b, N(a))
            for x in result if isinstance(result, tuple) else (result,):
                self.assertIsInstance(x, nk.Decimal)

    def test_unary(self):
        rng = random.Random(437)
        cases = list(EDGES) + [random_decimal(rng) for _ in range(500)]
        for a in cases:
            for f in (operator.pos, operator.neg, abs):
                self.use(random_context(rng))
                self.check(f, a)

    def test_power(self):
        rng = random.Random(438)
        for ctx in (d.Context(), d.Context(prec=5, traps=[])):
            self.use(ctx)
            for a in EDGES:
                for b in EDGES:
                    self.check(operator.pow, a, b)
        for _ in range(2500):
            self.use(random_context(rng))
            a = random_decimal(rng, 5)
            self.check_power(a, rng.randrange(-40, 40))
            self.check_power(rng.randrange(-9, 40), random_decimal(rng, 2))
            self.check_power(a, random_decimal(rng, 2))

    def check_power(self, a, b):
        # Python rounds a power more than once in some cases. Compute it with
        # guard digits instead, then round once in the direction of the context.
        ctx = d.getcontext()
        wide = d.Context(prec=ctx.prec + 40, Emin=d.MIN_EMIN, Emax=d.MAX_EMAX,
                         traps=[d.InvalidOperation, d.DivisionByZero])
        try:
            z = wide.power(a, b)
        except ArithmeticError:
            self.check(operator.pow, a, b)
            return
        if z and z.is_infinite() and wide.flags[d.Overflow]:
            z = d.Decimal((z.is_signed(), (1,), 10**9))
        elif not z and wide.flags[d.Inexact]:
            z = d.Decimal((z.is_signed(), (1,), -(10**9)))
        quiet = ctx.copy()
        quiet.traps = dict.fromkeys(SIGNALS, False)
        expected = quiet.plus(z)
        with nk.localcontext(traps=[]):
            result = (N(a) ** (N(b) if isinstance(b, d.Decimal) else b)).to_decimal()
        self.assertTrue(result == expected or result.is_nan() and expected.is_nan(),
                        (a, b, ctx, result, expected))
        # The representation and flags agree whenever the values do. Python
        # does not apply the exponent limits to a power of one.
        if quiet.power(a, b) == result and a not in (1, -1):
            self.check(operator.pow, a, b)

    def test_unsupported_operands(self):
        x = N("1.5")
        for other in (1.5, 1j, "1", None, Fraction(1, 2), nk.Rational(Fraction(1, 2)), [1]):
            for f in BINARY + (operator.pow,):
                for args in ((x, other), (other, x)):
                    with self.assertRaises(TypeError):
                        f(*args)
        with self.assertRaises(TypeError):
            pow(x, 2, 5)
        with self.assertRaises(TypeError):
            pow(2, x, 5)

    def test_in_place_operators_rebind(self):
        x = y = N("1.5")
        y += 1
        y *= 2
        y -= d.Decimal("0.5")
        y /= 3
        self.assertEqual((x, y), (d.Decimal("1.5"), d.Decimal("1.5")))
        self.assertIsNot(x, y)


class Comparisons(Contextual):
    def test_decimal_edges(self):
        for ctx in (d.Context(), d.Context(traps=[]), d.Context(prec=1, Emax=0, Emin=0)):
            self.use(ctx)
            for f in COMPARISONS:
                for a in EDGES:
                    for b in EDGES:
                        self.check(f, a, b)
                        self.check(f, a, b, native=(N(a), b))
                        self.check(f, a, b, native=(a, N(b)))

    def test_other_numbers(self):
        rng = random.Random(439)
        others = [0, 1, -1, True, 10**30, 0.0, -0.0, 0.5, 0.1, 1e300, 5e-324, math.inf,
                  -math.inf, math.nan, Fraction(1, 2), Fraction(1, 3), Fraction(-29, 4),
                  Fraction(10**40, 3), complex(0.5, 0), complex(0.5, 1), "1", None]
        values = list(EDGES) + [d.Decimal(0.1), d.Decimal(1e300), d.Decimal(10) ** 30]
        for a in values:
            for other in others:
                self.use(d.Context(traps=[s for s in SIGNALS if rng.random() < 0.3]))
                for f in COMPARISONS:
                    self.check(f, a, other)
                    self.check(f, other, a)

    def test_close_values(self):
        rng = random.Random(440)
        self.use(d.Context(prec=1))
        for _ in range(1500):
            a = d.Decimal((rng.randrange(2), (rng.randrange(1, 10),) * rng.randrange(1, 30),
                           rng.randrange(-30, 30)))
            exact = Fraction(a)
            q = rng.randrange(1, 10**9)
            for b in (exact, exact + Fraction(rng.randrange(-1, 2), 10**40), exact / q * q,
                      Fraction(round(exact * q), q), round(exact), float(exact)):
                for f in COMPARISONS:
                    want = f(exact, b)
                    self.assertIs(f(N(a), b), want)
                    self.assertIs(f(b, a if isinstance(b, int) else N(a)), f(b, exact))
                    if isinstance(b, (int, Fraction)):
                        r = nk.Rational(Fraction(b))
                        self.assertIs(f(N(a), r), want)
                        self.assertIs(f(r, N(a)), f(b, exact))
                        self.assertIs(f(r, a), f(b, exact))
                        self.assertIs(f(a, r), want)

    def test_any_rational_class(self):
        class Index:
            def __init__(self, n):
                self.n = n

            def __index__(self):
                return self.n

        class Ratio:
            def __init__(self, n, m):
                self.numerator, self.denominator = n, m

        numbers.Rational.register(Ratio)
        for x in (N("-1.5"), nk.Rational(Fraction(-3, 2))):
            self.assertTrue(x == Ratio(-3, 2) and x < Ratio(Index(5), Index(2)))
            for bad in (Ratio(1.5, 2), Ratio(1, None)):
                with self.assertRaises(TypeError):
                    x == bad
            for bad in (Ratio(1, 0), Ratio(1, -2)):
                with self.assertRaises(ValueError):
                    x == bad

    def test_huge_exponents_do_not_expand(self):
        x = N("1E+999999999999999999")
        y = N("-1E-999999999999999999")
        self.assertTrue(x > 10**1000 and x > Fraction(10**1000, 3) and x > 1e308)
        self.assertTrue(-1 < y < 0 and y < Fraction(1, 7) and y != 0 and y != 0.0)
        self.assertTrue(x < math.inf and x > nk.Rational(Fraction(5, 3)))


class Hashing(Contextual):
    def test_equal_numbers_hash_equal(self):
        rng = random.Random(441)
        for _ in range(1500):
            a = d.Decimal((rng.randrange(2),
                           tuple(rng.randrange(10) for _ in range(rng.choice((3, 30, 90)))),
                           rng.randrange(-60, 60)))
            self.assertEqual(hash(N(a)), hash(a))
            r = nk.Rational(Fraction(a))
            self.assertEqual(hash(r), hash(a))
            self.assertEqual(hash(r), hash(Fraction(a)))
            f = Fraction(rng.getrandbits(rng.choice((8, 60, 128, 300))) + 1,
                         rng.getrandbits(rng.choice((8, 60, 128, 300))) + 1)
            self.assertEqual(hash(nk.Rational(-f)), hash(-f))
        p = sys.hash_info.modulus
        for n in (0, 1, -1, -2, p, -p, p - 1, p + 1, 1 - p, 2**200, 10**400):
            self.assertEqual(hash(N(n)), hash(n))
            self.assertEqual(hash(nk.Rational(Fraction(n))), hash(n))
        for x in (0.5, -0.0, 1e300, math.inf, -math.inf):
            self.assertEqual(hash(N(x)), hash(x))
        for x in (Fraction(1, p), Fraction(-3, p), Fraction(1, p * 4)):
            self.assertEqual(hash(nk.Rational(x)), hash(x))
        self.assertEqual({N("1.0"): "x"}[1], "x")
        self.assertEqual(len({N("1.50"), d.Decimal("1.5"), Fraction(3, 2), 1.5,
                              nk.Rational(Fraction(3, 2))}), 1)

    def test_extreme_exponents(self):
        for s in ("7E+999999999999999999", "-3E-999999999999999999", "12E+9999999"):
            self.assertEqual(hash(N(s)), hash(d.Decimal(s)))

    def test_nan(self):
        x = N("NaN")
        self.assertEqual(hash(x), object.__hash__(x))
        with self.assertRaises(TypeError):
            hash(N("sNaN"))
        self.assertFalse(any(nk.getcontext().flags.values()))


class Conversions(Contextual):
    def test_decimal(self):
        rng = random.Random(442)
        cases = list(EDGES) + [random_decimal(rng) for _ in range(1500)]
        cases += [d.Decimal(s) for s in ("1E+400", "-1E+400", "1E-400", "2.5", "-3.5", "0.5",
                                         "4.9406564584124654E-324", "1.7976931348623157E+308")]
        for a in cases:
            self.use(random_context(rng))
            for f in (int, float, bool, round, math.trunc, math.floor, math.ceil):
                self.check(f, a)
            for places in (-20, -3, -1, 0, 1, 2, 19):
                self.check(round, a, places)

    def test_float_is_correctly_rounded(self):
        rng = random.Random(443)
        for _ in range(500):
            x = math.ldexp(rng.random() + 1, rng.randrange(-1070, 1000))
            midpoint = (Fraction(x) + Fraction(math.nextafter(x, math.inf))) / 2
            with d.localcontext(d.Context(prec=1200)):
                a = d.Decimal(midpoint.numerator) / midpoint.denominator
            for y in (a, a.next_plus(d.Context(prec=1200)), a.next_minus(d.Context(prec=1200))):
                self.assertEqual(float(N(y)), float(y))

    def test_bounded_conversions(self):
        tiny, huge = N("-1E-999999999999999999"), N("1E+999999999999999999")
        self.assertEqual((int(tiny), round(tiny), math.floor(tiny), math.ceil(tiny)), (0, 0, -1, 0))
        self.assertEqual((float(tiny), float(huge)), (-0.0, math.inf))
        for f in (int, round, math.floor, math.ceil, math.trunc):
            with self.assertRaises(OverflowError):
                f(huge)
        with self.assertRaises(OverflowError):
            round(huge, 10**30)
        with self.assertRaises(d.InvalidOperation):
            round(huge, 2)
        # A supplied integer can have more than ten million digits.
        # Its low-order +1 is well below the rounding boundary here.
        with nk.localcontext(prec=16, Emax=20_000_000):
            value = N(1) + (1 << 40_000_000)
            self.assertEqual(value.to_decimal(), d.Decimal("6.707477859670320E+12041199"))

    def test_text(self):
        for a in EDGES + (d.Decimal("1.5E-7"), d.Decimal("0.000001"), d.Decimal("12E+5"),
                          d.Decimal("1E-999999999999999999")):
            self.assertEqual(str(N(a)), str(a))
            self.assertEqual(f"{N(a)}", str(a))
            back = eval(repr(N(a)), {"numkit_py": nk, "Decimal": d.Decimal})
            self.assertEqual(plain(back), plain(a))
        r = nk.Rational(Fraction(-3, 7))
        self.assertEqual(str(r), "-3/7")
        self.assertEqual(str(nk.Rational(Fraction(4))), "4")
        self.assertEqual(eval(repr(r), {"numkit_py": nk, "Fraction": Fraction}), r)

    def test_copy_and_pickle(self):
        for a in EDGES + (d.Decimal("1E-999999999999999999"), d.Decimal("7" * 5000)):
            x = N(a)
            self.assertIs(copy.copy(x), x)
            self.assertIs(copy.deepcopy(x), x)
            for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
                y = pickle.loads(pickle.dumps(x, protocol))
                self.assertIsInstance(y, nk.Decimal)
                self.assertEqual(plain(y), plain(a))
        r = nk.Rational(Fraction(-(1 << 20000), 3))
        self.assertIs(copy.copy(r), r)
        self.assertIs(copy.deepcopy(r), r)
        for protocol in range(2, pickle.HIGHEST_PROTOCOL + 1):
            self.assertEqual(plain(pickle.loads(pickle.dumps(r, protocol))), plain(r))

    def test_number_classes(self):
        self.assertIsInstance(N(1), numbers.Number)
        self.assertNotIsInstance(N(1), numbers.Real)
        r = nk.Rational(Fraction(-3, 7))
        self.assertIsInstance(r, numbers.Rational)
        self.assertEqual(Fraction(r), Fraction(-3, 7))
        self.assertEqual((r.numerator, r.denominator), (-3, 7))
        self.assertEqual((r.real, r.imag, r.conjugate()), (r, 0, r))


class RationalOperators(unittest.TestCase):
    def values(self, rng):
        bits = rng.choice((3, 30, 70, 200, 600))
        n, m = rng.getrandbits(bits) - (1 << (bits - 1)), rng.getrandbits(bits) + 1
        return Fraction(n, m)

    def test_arithmetic(self):
        rng = random.Random(444)
        for _ in range(3000):
            a, b, n = self.values(rng), self.values(rng), rng.randrange(-5, 6)
            f = rng.choice(BINARY)
            expected = outcome(f, a, b)
            x, y = nk.Rational(a), nk.Rational(b)
            for args in ((x, y), (x, b), (a, y)):
                self.assertEqual(outcome(f, *args), expected, (f, a, b))
            self.assertEqual(outcome(f, x, n), outcome(f, a, n))
            self.assertEqual(outcome(f, n, y), outcome(f, n, b))
            for g in (operator.pos, operator.neg, abs, bool, int, math.floor, math.ceil,
                      math.trunc, round, float):
                self.assertEqual(outcome(g, x), outcome(g, a), (g, a))
            for places in (-2, 0, 1, 7):
                self.assertEqual(outcome(round, x, places), outcome(round, a, places))
            for g in COMPARISONS:
                self.assertIs(g(x, y), g(a, b))
                self.assertIs(g(x, n), g(a, n))
                self.assertIs(g(n, x), g(n, a))
                self.assertIs(g(x, float(a)), g(a, float(a)))

    def test_zero_divisors(self):
        zero, one = nk.Rational(Fraction()), nk.Rational(Fraction(1))
        for f in (operator.truediv, operator.floordiv, operator.mod, divmod):
            for args in ((one, zero), (one, 0), (1, zero), (zero, zero)):
                with self.assertRaises(ZeroDivisionError):
                    f(*args)
        with self.assertRaises(ZeroDivisionError):
            zero ** -1

    def test_power(self):
        for a in (Fraction(), Fraction(1), Fraction(-1), Fraction(-3, 7), Fraction(2)):
            for n in (0, 1, 2, 3, -1, -5, 64, -200):
                x = nk.Rational(a)
                self.assertEqual(outcome(pow, x, n), outcome(pow, a, n))
                self.assertEqual(outcome(pow, x, Fraction(n)), outcome(pow, a, n))
                self.assertEqual(outcome(pow, 3, nk.Rational(Fraction(n))),
                                 plain(Fraction(3) ** n))
        for a, n, want in ((1, 10**30, 1), (-1, 10**30 + 1, -1), (-1, -(10**30), 1), (0, 10**30, 0)):
            self.assertEqual(nk.Rational(Fraction(a)) ** n, want)
        for n in (10**30, -(10**30)):
            with self.assertRaises(OverflowError):
                nk.Rational(Fraction(3, 2)) ** n
        # Memory cannot hold 2**51 digits.
        for n in (2**31 - 1, -(2**31)):
            with self.assertRaises(OverflowError):
                nk.Rational(Fraction(1 << 2**22, 3)) ** n
        with self.assertRaises(ZeroDivisionError):
            nk.Rational(Fraction()) ** -(10**30)
        with self.assertRaises(ValueError):
            nk.Rational(Fraction(4)) ** Fraction(1, 2)
        with self.assertRaises(TypeError):
            pow(nk.Rational(Fraction(4)), 2, 3)

    def test_unsupported_operands(self):
        x = nk.Rational(Fraction(1, 2))
        for other in (0.5, 1j, "1", None, d.Decimal(1), N(1)):
            for f in BINARY + (operator.pow,):
                for args in ((x, other), (other, x)):
                    with self.assertRaises(TypeError):
                        f(*args)

    def test_float_comparisons(self):
        x = nk.Rational(Fraction(1, 10))
        self.assertFalse(x == 0.1 or x == math.nan or x < math.nan or x > math.nan)
        self.assertTrue(x < math.inf and x > -math.inf and x != math.nan and x < 0.1)
        self.assertTrue(nk.Rational(Fraction(1, 2)) == 0.5 == nk.Rational(Fraction(1, 2)))
        self.assertTrue(nk.Rational(Fraction(1, 2)) == complex(0.5, 0))

    def test_resource_limits(self):
        x = nk.Rational(Fraction(1, 3))
        for places in (10**30, -(10**30), 2**60, -(2**60)):
            with self.assertRaises(OverflowError):
                round(x, places)
        with self.assertRaises(OverflowError):
            float(nk.Rational(Fraction(10**400)))
        self.assertEqual(float(nk.Rational(Fraction(1, 10**400))), 0.0)


class ContextMethods(unittest.TestCase):
    """Explicit contexts, compared with the methods of decimal.Context."""

    def test_against_python(self):
        rng = random.Random(445)
        ambient = nk.getcontext()
        before = ambient.flags
        for _ in range(8000):
            ctx = random_context(rng)
            native = nk.Context(ctx)
            a, b = random_decimal(rng), random_decimal(rng)
            if rng.random() < 0.2:
                a = rng.randrange(-(10**30), 10**30)
            if rng.random() < 0.2:
                b = rng.randrange(-30, 30)
            for name in ("plus", "minus", "abs"):
                self.check(ctx, native, name, a)
            for name in ("add", "subtract", "multiply", "divide", "divide_int", "remainder",
                         "divmod", "quantize"):
                self.check(ctx, native, name, a, b)
        self.assertEqual(ambient.flags, before)

    def check(self, ctx, native, name, *args):
        # Flags stay set, so later operations also check that they do not
        # trigger a trap again.
        expected = outcome(getattr(ctx, name), *args)
        imported = [N(x) if isinstance(x, d.Decimal) else x for x in args]
        for values in (args, imported):
            self.assertEqual(outcome(getattr(native, name), *values), expected,
                             (name, args, ctx))
        self.assertEqual(native.flags, dict(ctx.flags), (name, args, ctx))

    def test_power(self):
        ctx = nk.Context(d.Context(prec=5, traps=[d.Inexact]))
        self.assertEqual(ctx.power(3, 4), 81)
        with self.assertRaises(d.Inexact):
            ctx.power(3, -4)

    def test_rejected_operands(self):
        ctx = nk.Context(d.Context())
        for bad in (1.5, "1", None, Fraction(1, 2), nk.Rational(Fraction(1))):
            for f in (ctx.add, ctx.divide, ctx.divmod, ctx.power, ctx.quantize):
                with self.assertRaises(TypeError):
                    f(1, bad)
                with self.assertRaises(TypeError):
                    f(bad, 1)
            with self.assertRaises(TypeError):
                ctx.plus(bad)


class CurrentContext(Contextual):
    def test_default(self):
        def read(out):
            out.append(nk.getcontext())
        found = []
        # Free-threaded Python passes the variables of the caller by default.
        thread = threading.Thread(target=contextvars.Context().run, args=(read, found))
        thread.start()
        thread.join()
        ctx, default = found[0].to_decimal_context(), d.DefaultContext
        for name in ("prec", "rounding", "Emin", "Emax", "capitals", "clamp"):
            self.assertEqual(getattr(ctx, name), getattr(default, name))
        self.assertEqual(ctx.traps, default.traps)
        self.assertFalse(any(ctx.flags.values()))
        self.assertIsNot(found[0], nk.getcontext())

    def test_operators_use_the_current_context(self):
        ctx = nk.Context(d.Context(prec=3, traps=[d.Inexact]))
        nk.setcontext(ctx)
        self.assertIs(nk.getcontext(), ctx)
        with self.assertRaises(d.Inexact):
            N(1) / 3
        self.assertTrue(ctx.flags[d.Inexact] and ctx.flags[d.Rounded])
        # A set flag neither triggers a trap nor hides the next one.
        self.assertEqual(N(1) + 2, 3)
        with self.assertRaises(d.Inexact):
            N(2) / 3
        self.assertFalse(d.getcontext().flags[d.Inexact])

    def test_specific_exceptions(self):
        self.use(d.Context())
        for signal, f in (
            (d.DivisionByZero, lambda x: x / 0), (ZeroDivisionError, lambda x: x / 0),
            (d.InvalidOperation, lambda x: x % 0), (d.InvalidOperation, lambda x: x < N("NaN")),
            (d.Overflow, lambda x: x * d.Decimal("1E+999999") * 1000),
        ):
            with self.assertRaises(signal):
                f(N(9))

    def test_localcontext(self):
        outer = nk.getcontext()
        with nk.localcontext(prec=5, rounding=d.ROUND_UP, traps=[]) as ctx:
            self.assertIs(nk.getcontext(), ctx)
            self.assertEqual(str(N(1) / 3), "0.33334")
            with nk.localcontext() as inner:
                self.assertIsNot(inner, ctx)
                self.assertEqual(inner.precision, 5)
                N(1) / 0
                self.assertTrue(inner.flags[d.DivisionByZero])
            self.assertFalse(ctx.flags[d.DivisionByZero])
            self.assertTrue(ctx.flags[d.Inexact])
        self.assertIs(nk.getcontext(), outer)
        with self.assertRaises(KeyError):
            with nk.localcontext(ctx):
                raise KeyError
        self.assertIs(nk.getcontext(), outer)
        with nk.localcontext(d.Context(prec=9), Emax=10) as ctx:
            self.assertEqual((ctx.precision, ctx.to_decimal_context().Emax), (9, 10))
        for bad in (dict(precision=3), dict(prec="3")):
            with self.assertRaises(TypeError):
                nk.localcontext(**bad)
        with self.assertRaises(ValueError):
            nk.localcontext(prec=0)
        with self.assertRaises(TypeError):
            nk.localcontext(3)
        with self.assertRaises(TypeError):
            nk.setcontext(d.Context())

    def test_nested_use_of_one_manager(self):
        outer, manager = nk.getcontext(), nk.localcontext(prec=4)
        with manager as first:
            with manager as second:
                self.assertIs(first, second)
            self.assertIs(nk.getcontext(), first)
        self.assertIs(nk.getcontext(), outer)

    def test_interleaved_use_of_one_manager(self):
        a, b = contextvars.Context(), contextvars.Context()
        first = nk.Context(d.Context(prec=8))
        second = nk.Context(d.Context(prec=12))
        a.run(nk.setcontext, first)
        b.run(nk.setcontext, second)
        manager = nk.localcontext(prec=4)
        a.run(manager.__enter__)
        b.run(manager.__enter__)
        a.run(manager.__exit__, None, None, None)
        self.assertIs(a.run(nk.getcontext), first)
        self.assertEqual(b.run(nk.getcontext).precision, 4)
        b.run(manager.__exit__, None, None, None)
        self.assertIs(b.run(nk.getcontext), second)

    def test_threads(self):
        barrier, errors = threading.Barrier(4), []

        def work(prec):
            try:
                with nk.localcontext(prec=prec) as ctx:
                    barrier.wait()
                    for _ in range(300):
                        x = N(1) / 3
                        assert x.to_decimal() == d.Context(prec=prec).divide(1, 3)
                    assert ctx.flags[d.Inexact]
                assert not nk.getcontext().flags[d.Inexact]
            except BaseException as e:
                errors.append(e)

        threads = [threading.Thread(target=work, args=(p,)) for p in (3, 9, 28, 2000)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(errors, [])

    def test_shared_context(self):
        # Concurrent operations on one context lose no flags and never
        # report a borrowed object.
        ctx, errors = nk.Context(d.Context(prec=5000, traps=[])), []

        def work(f):
            try:
                for _ in range(200):
                    f()
            except BaseException as e:
                errors.append(e)

        threads = [threading.Thread(target=work, args=(f,)) for f in (
            lambda: ctx.divide(N(1), N(3)), lambda: ctx.divide(N(1), N(0)),
            lambda: ctx.flags, lambda: ctx.divide(N(0), N(0)))]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(errors, [])
        raised = {s for s, on in ctx.flags.items() if on}
        self.assertEqual(raised, {d.Inexact, d.Rounded, d.DivisionByZero, d.InvalidOperation})

    def test_tasks(self):
        async def work(prec):
            with nk.localcontext(prec=prec):
                for _ in range(5):
                    await asyncio.sleep(0)
                    self.assertEqual(len(str(N(1) / 3)), prec + 2)

        async def main():
            await asyncio.gather(*(work(p) for p in range(2, 12)))
        asyncio.run(main())

    def test_context_copies(self):
        ctx = nk.Context(d.Context(prec=6, capitals=0, clamp=1, traps=[d.Rounded],
                                   flags=[d.Subnormal, d.FloatOperation]))
        copies = [ctx.copy(), copy.copy(ctx), copy.deepcopy(ctx), pickle.loads(pickle.dumps(ctx)),
                  eval(repr(ctx), {"numkit_py": nk, **vars(d)})]
        for other in copies:
            self.assertEqual(repr(other.to_decimal_context()), repr(ctx.to_decimal_context()))
            other.clear_flags()
            self.assertTrue(ctx.flags[d.Subnormal])
        nk.setcontext(ctx)
        self.assertEqual(str(N("1E+5")), "1e+5")


if __name__ == "__main__":
    unittest.main()
