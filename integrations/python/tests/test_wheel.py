"""Integration tests against a wheel installed in a clean Python environment."""
import decimal as d
import random
import unittest
from fractions import Fraction

import numkit_py as nk


MODES = (
    d.ROUND_CEILING,
    d.ROUND_FLOOR,
    d.ROUND_UP,
    d.ROUND_DOWN,
    d.ROUND_HALF_UP,
    d.ROUND_HALF_DOWN,
    d.ROUND_HALF_EVEN,
    d.ROUND_05UP,
)


class Interchange(unittest.TestCase):
    def test_fraction_integer_components(self):
        # Both components exceed CPython's usual integer-to-string digit limit.
        huge = 1 << 20000
        for x in (Fraction(), Fraction(-3, 7), Fraction(huge), Fraction(-huge, huge + 1)):
            result = nk.Rational(x).to_fraction()
            self.assertIsInstance(result, Fraction)
            self.assertEqual(result.as_integer_ratio(), x.as_integer_ratio())

    def test_decimal_tuples(self):
        with d.localcontext() as ambient:
            ambient.prec = 3
            ambient.traps[d.Inexact] = True
            ambient.clear_flags()
            for literal in (
                "-0.000", "0E+37", "-1.2300", "1E-40000", "9" * 5000,
                "-Infinity", "Infinity", "-NaN", "NaN1001", "sNaN", "-sNaN901",
                "-sNaN" + "7" * 90,
            ):
                original = d.Decimal(literal)
                result = nk.Decimal(original).to_decimal()
                self.assertIsInstance(result, d.Decimal)
                self.assertEqual(result.as_tuple(), original.as_tuple())
            self.assertFalse(any(ambient.flags.values()))

    def test_exact_decimal_to_fraction(self):
        for x in ("-0", "1.20", "-1.234E+129", "7.000E-203"):
            value = d.Decimal(x)
            self.assertEqual(nk.Decimal(value).to_rational().to_fraction(), Fraction(value))
        for invalid in ("Infinity", "NaN", "sNaN", "1E+999999999999999"):
            with self.assertRaises(ValueError):
                nk.Decimal(d.Decimal(invalid)).to_rational()
        wide = nk.Decimal(d.Decimal("1E+10000001")).to_rational()
        self.assertTrue(wide == nk.Decimal(d.Decimal("1E+10000001")))

    def test_type_and_resource_limits(self):
        for constructor, value in ((nk.Decimal, 0.1), (nk.Rational, 7), (nk.Context, None)):
            with self.assertRaises(TypeError):
                constructor(value)
        wide = nk.Context(d.Context(prec=10_000_001))
        self.assertEqual(wide.precision, 10_000_001)
        self.assertEqual(wide.to_decimal_context().prec, wide.precision)
        self.assertEqual(wide.add(1, 1).to_decimal(), d.Decimal(2))


class Arithmetic(unittest.TestCase):
    def test_context_snapshots(self):
        ctx = d.Context(prec=7, Emin=-21, Emax=45, rounding=d.ROUND_FLOOR,
                        capitals=0, clamp=1, flags=[d.Inexact, d.FloatOperation],
                        traps=[d.Clamped, d.Inexact, d.FloatOperation])
        native = nk.Context(ctx)
        self.assertEqual(native.precision, 7)
        self.assertEqual(native.rounding, d.ROUND_FLOOR)
        back = native.to_decimal_context()
        for name in ("prec", "Emin", "Emax", "rounding", "capitals", "clamp", "flags", "traps"):
            self.assertEqual(getattr(back, name), getattr(ctx, name))
        native.flags[d.Inexact] = False
        native.traps[d.Clamped] = False
        self.assertEqual(native.flags, dict(ctx.flags))
        self.assertEqual(native.traps, dict(ctx.traps))
        native.clear_flags()
        self.assertFalse(any(native.flags.values()))
        self.assertTrue(ctx.flags[d.Inexact] and back.flags[d.Inexact])
        self.assertEqual(native.traps, dict(ctx.traps))

    def test_inexact_traps_in_both_directions(self):
        ctx = d.Context(prec=3, traps=[d.Inexact], flags=[d.Inexact])
        native = nk.Context(ctx)
        # An old sticky flag must not trigger a new trap.
        half = nk.Rational(Fraction(1, 2)).to_decimal(native)
        self.assertEqual(half.to_decimal(), d.Decimal("0.5"))
        native.clear_flags()
        with self.assertRaises(d.Inexact):
            nk.Rational(Fraction(1, 3)).to_decimal(native)
        self.assertTrue(native.flags[d.Inexact] and native.flags[d.Rounded])
        exported = native.to_decimal_context()
        exported.clear_flags()
        with self.assertRaises(d.Inexact):
            exported.divide(1, 3)
        self.assertEqual(native.flags, dict(exported.flags))
        native.clear_flags()
        with self.assertRaises(d.Inexact):
            nk.Decimal(d.Decimal("12.34")).round(native)
        self.assertTrue(native.flags[d.Inexact])

    def test_disabled_default_traps(self):
        for a, b in (("0", "0"), ("1", "0"), ("1e+9", "1")):
            ctx = d.Context(prec=3, Emin=-2, Emax=2, traps=[])
            native = nk.Context(ctx)
            x, y = d.Decimal(a), d.Decimal(b)
            result = native.divide(nk.Decimal(x), nk.Decimal(y)).to_decimal()
            self.assertEqual(result.as_tuple(), ctx.divide(x, y).as_tuple())
            # CPython can group different invalid subconditions under one
            # public signal, so compare the public mapping of Booleans.
            self.assertEqual(native.flags, dict(ctx.flags))
            self.assertFalse(any(native.traps.values()))

    def test_context_signal_priority(self):
        for a, b, expected in (
            ("1", "0", d.DivisionByZero),
            ("0", "0", d.InvalidOperation),
            ("sNaN7", "1", d.InvalidOperation),
            ("1e+9", "1", d.Overflow),
            ("1e-9", "1", d.Underflow),
        ):
            ctx = d.Context(prec=3, Emin=-2, Emax=2)
            for signal in ctx.traps:
                ctx.traps[signal] = True
            native = nk.Context(ctx)
            x, y = d.Decimal(a), d.Decimal(b)
            with self.assertRaises(expected):
                ctx.divide(x, y)
            with self.assertRaises(expected):
                native.divide(nk.Decimal(x), nk.Decimal(y))
            self.assertEqual(native.flags, dict(ctx.flags))

    def test_explicit_rounding_and_nan_payloads(self):
        for mode in MODES:
            for literal in ("2.5", "-2.5", "5.1", "-0.000", "Infinity", "-sNaN123", "NaN321"):
                ctx = d.Context(prec=1, rounding=mode, traps=[])
                native = nk.Context(ctx)
                value = d.Decimal(literal)
                expected = ctx.plus(value) if value.is_nan() else ctx.create_decimal(value)
                result = nk.Decimal(value).round(native).to_decimal()
                self.assertEqual(result.as_tuple(), expected.as_tuple())
                self.assertEqual(native.flags, dict(ctx.flags))

    def test_rounding_and_division_against_python(self):
        rng = random.Random(20)
        for i in range(512):
            digits = tuple(rng.randrange(10) for _ in range(rng.randrange(1, 17)))
            a = d.Decimal((rng.randrange(2), digits, rng.randrange(-70, 70)))
            b = d.Decimal(rng.randrange(-1000, 1001))
            ctx = d.Context(prec=rng.randrange(1, 14), Emin=-rng.randrange(25),
                            Emax=rng.randrange(25), clamp=rng.randrange(2),
                            traps=[], rounding=rng.choice(MODES))
            native = nk.Context(ctx)
            if i % 2:
                expected = ctx.divide(a, b)
                result = native.divide(nk.Decimal(a), nk.Decimal(b))
            else:
                expected = ctx.create_decimal(a)
                result = nk.Decimal(a).round(native)
            self.assertEqual(result.to_decimal().as_tuple(), expected.as_tuple())
            self.assertEqual(native.flags, dict(ctx.flags))


if __name__ == "__main__":
    unittest.main()
