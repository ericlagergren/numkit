"""Signed runtime-scale arithmetic through the installed extension."""
import asyncio
import copy
import decimal as d
import numbers
import pickle
import random
import unittest

import numkit_py as nk


S = nk.Scaled128
MIN, MAX = -(1 << 127), (1 << 127) - 1
LOW, HIGH = -(1 << 31), (1 << 31) - 1
MODES = (
    d.ROUND_CEILING, d.ROUND_FLOOR, d.ROUND_UP, d.ROUND_DOWN,
    d.ROUND_HALF_UP, d.ROUND_HALF_DOWN, d.ROUND_HALF_EVEN, d.ROUND_05UP,
)


def raised(ctx):
    return {signal for signal, active in ctx.flags.items() if active}


class Scaled(unittest.TestCase):
    def setUp(self):
        self.addCleanup(nk.setcontext, nk.getcontext())
        self.ctx = nk.Context(d.Context(traps=[]))
        nk.setcontext(self.ctx)

    def test_exact_interchange_and_limits(self):
        for text in ("1.2300", "-2E+3", "0.00", "-0E+7", str(MIN), str(MAX)):
            value = d.Decimal(text)
            x = S.from_decimal(value)
            self.assertEqual(x.scale, -value.as_tuple().exponent)
            self.assertEqual(x.coefficient, int(value.scaleb(x.scale, d.Context(prec=40))))
            expected = value.copy_abs() if value.is_zero() else value
            self.assertEqual(x.to_decimal().as_tuple(), expected.as_tuple())
        for bad in ("NaN", "sNaN", "Infinity", "-Infinity"):
            with self.assertRaises(ValueError):
                S.from_decimal(d.Decimal(bad))
        # Even an exact fit at a coarser quantum would lose the supplied scale.
        for bad in (str(MAX + 1), str(MIN - 1), "2" + "0" * 38, "0E+2147483649", "1E-2147483648"):
            with self.assertRaises(OverflowError):
                S.from_decimal(d.Decimal(bad))
        for args in ((MAX + 1,), (MIN - 1,), (0, LOW - 1), (1, HIGH + 1)):
            with self.assertRaises(OverflowError):
                S(*args)
        for value in (1.5, "1.5"):
            with self.assertRaises(TypeError):
                S(value)
            with self.assertRaises(TypeError):
                S.from_decimal(value)
        self.assertFalse(raised(self.ctx))

    def test_values_hash_and_pickle(self):
        for x in (S(100, 2), S(-1), S(MIN, HIGH), S(MAX, LOW), S(0, HIGH)):
            self.assertIsInstance(x, numbers.Number)
            self.assertIs(copy.copy(x), x)
            self.assertIs(copy.deepcopy(x), x)
            y = pickle.loads(pickle.dumps(x))
            self.assertEqual((x.coefficient, x.scale), (y.coefficient, y.scale))
            self.assertEqual(x, y)
            self.assertEqual(repr(x), f"numkit_py.Scaled128({x.coefficient}, {x.scale})")
            self.assertLess(len(str(x)), 64)
            self.assertEqual(str(x), str(x.to_decimal()))
            self.assertEqual(S.from_decimal(x.to_decimal()).scale, x.scale)
            self.assertEqual(hash(x), hash(x.to_decimal()))
            self.assertEqual(bool(x), bool(x.coefficient))
            with self.assertRaises(AttributeError):
                x.scale = 2
        self.assertEqual(len({1, S(1), S(100, 2)}), 1)
        self.assertEqual(len({0, S(0, LOW), S(0, HIGH)}), 1)
        self.assertEqual(hash(S(-1)), hash(-1))
        self.assertEqual(S(1, -39), 10**39)
        self.assertEqual(hash(S(1, -39)), hash(10**39))
        self.assertLess(S(1, HIGH), S(1, LOW))
        self.assertGreater(S(1, LOW), 1 << 20000)
        self.assertTrue(-(1 << 20000) < S(-1, HIGH) < 0)
        self.assertFalse(raised(self.ctx))

    def test_operators(self):
        x = S(125, 2)
        self.assertEqual(x + 2, 2 + x)
        self.assertEqual((2 + x).to_decimal().as_tuple(), d.Decimal("3.25").as_tuple())
        self.assertEqual(2 - x, S(75, 2))
        self.assertEqual(x - 2, S(-75, 2))
        self.assertEqual(x * 2, 2 * x)
        self.assertEqual(x * S(20, 1), S(2500, 3))
        self.assertEqual((x * S(20, 1)).scale, 3)
        self.assertEqual(1 / x, S(8, 1))
        self.assertEqual(x / 2, S(625, 3))
        self.assertIs(+x, x)
        self.assertEqual(abs(-x), x)
        self.assertFalse(raised(self.ctx))
        for y in (1.25, d.Decimal("1.25"), "1", object()):
            for method in (S.__add__, S.__mul__, S.__sub__, S.__truediv__, S.__eq__, S.__lt__):
                self.assertIs(method(x, y), NotImplemented)
            with self.assertRaises(TypeError):
                x + y
            with self.assertRaises(TypeError):
                x.div_to(y, 2)
        with self.assertRaises(OverflowError):
            x * (MAX + 1)
        self.assertFalse(raised(self.ctx))

    def test_decimal_reference(self):
        rng = random.Random(435)
        for mode in MODES:
            ctx = nk.Context(d.Context(prec=1, rounding=mode, Emin=0, Emax=0, clamp=1, traps=[]))
            # Each quotient here terminates exactly in fewer than 90 places.
            ref = d.Context(prec=90, rounding=mode, traps=[])
            for _ in range(100):
                x = S(rng.randint(-9999, 9999), rng.randint(-3, 4))
                y = S(rng.randint(-99, 99), rng.randint(-3, 4))
                z = S(rng.choice((-25, -8, 2, 5, 16, 125)), rng.randint(-3, 4))
                s = rng.randint(-5, 6)
                a, b, c = (n.to_decimal() for n in (x, y, z))
                quantum = d.Decimal((0, (1,), -s))
                for run, exact in (
                    (lambda: x.rescale(s, ctx), a),
                    (lambda: x.div_to(z, s, context=ctx), ref.divide(a, c)),
                    (lambda: x.mul_div_to(y, z, s, ctx), ref.divide(ref.multiply(a, b), c)),
                ):
                    ref.clear_flags()
                    ctx.clear_flags()
                    expected = ref.quantize(exact, quantum)
                    result = run()
                    self.assertEqual(result.scale, s)
                    self.assertEqual(result.to_decimal(), expected)
                    self.assertEqual(raised(ctx), raised(ref))
        self.assertFalse(raised(self.ctx))

    def test_fused_and_extreme(self):
        q = 63 * 10**35
        x, y = S(3 * 10**37 + 1, 2), S(21 * 10**36 + 1, 36)
        # The exact product is q + 0.51 + 10^-38. Fitting it to i128
        # before rescaling would introduce an exact half.
        self.assertEqual((x * y).rescale(0), q)
        self.assertEqual(x.mul_div_to(y, 1, 0), q + 1)
        self.assertEqual(S(MAX).mul_div_to(MAX, MAX, 0), MAX)
        tiny, huge = S(1, HIGH), S(1, LOW)
        self.assertEqual(tiny * huge, 10)
        self.assertEqual(tiny / huge, 0)
        self.assertEqual(tiny.rescale(LOW), 0)
        self.assertEqual(raised(self.ctx), {d.Rounded, d.Inexact})
        with nk.localcontext(prec=1, rounding=d.ROUND_UP, Emin=0, Emax=0) as ctx:
            ctx.clear_flags()
            self.assertEqual(S(MAX) * 1, MAX)
            self.assertFalse(raised(ctx))
            self.assertEqual((S(1) / 3).coefficient, int("3" * 37 + "4"))
            self.assertEqual(tiny.mul_div_to(tiny, huge, LOW), huge)
            self.assertEqual(raised(ctx), {d.Rounded, d.Inexact})

    def test_flags_and_trap_priority(self):
        self.assertEqual(S(0, 3).rescale(1).scale, 1)
        self.assertEqual(S(1) / 8, S(125, 3))
        self.assertFalse(raised(self.ctx))
        self.assertEqual(S(12000, 3).div_to(5, 2).scale, 2)
        self.assertEqual(raised(self.ctx), {d.Rounded})
        self.ctx.clear_flags()
        # This exact sum must remove one trailing zero to fit.
        self.assertEqual(S(MAX) + 3, S((MAX + 3) // 10, -1))
        self.assertEqual(raised(self.ctx), {d.Rounded})
        with nk.localcontext(traps=[d.Inexact, d.Rounded]) as local:
            local.clear_flags()
            with self.assertRaises(d.Inexact):
                S(1) / 3
            self.assertEqual(raised(local), {d.Inexact, d.Rounded})
            self.assertEqual(S(1) / 2, S(5, 1))
            with self.assertRaises(d.Rounded):
                S(1200, 3).rescale(2)
            with self.assertRaises(d.Inexact):
                S(1).mul_div_to(1, 3, 3)
        self.assertEqual(raised(self.ctx), {d.Rounded})

    def test_failures_without_nonfinite_results(self):
        for signal, fallback, run in (
            (d.DivisionByZero, ZeroDivisionError, lambda: S(1) / 0),
            (d.DivisionByZero, ZeroDivisionError, lambda: S(2).div_to(0, 3)),
            (d.InvalidOperation, ValueError, lambda: 0 / S(0)),
            (d.InvalidOperation, ValueError, lambda: S(1).mul_div_to(0, 0, 3)),
            (d.Overflow, OverflowError, lambda: -S(MIN)),
            (d.Overflow, OverflowError, lambda: abs(S(MIN))),
            (d.Overflow, OverflowError, lambda: S(MAX, LOW) + S(1, LOW)),
            (d.Overflow, OverflowError, lambda: S(MIN, LOW) - S(1, LOW)),
            (d.Overflow, OverflowError, lambda: S(MAX).rescale(1)),
            (d.Inexact, ArithmeticError, lambda: S(MAX) + 1),
            (d.Inexact, ArithmeticError, lambda: S(MIN) - 1),
        ):
            with self.subTest(signal=signal):
                self.ctx.clear_flags()
                with self.assertRaises(fallback) as err:
                    run()
                self.assertIs(type(err.exception), fallback)
                self.assertEqual(raised(self.ctx), {signal})
                with nk.localcontext(traps=[signal]) as local:
                    local.clear_flags()
                    with self.assertRaises(signal):
                        run()
                    self.assertEqual(raised(local), {signal})

    def test_context_isolation(self):
        async def worker(mode):
            with nk.localcontext(rounding=mode) as local:
                await asyncio.sleep(0)
                value = S(125, 2).rescale(1)
                await asyncio.sleep(0)
                return value.coefficient, raised(local)

        async def main():
            return await asyncio.gather(worker(d.ROUND_DOWN), worker(d.ROUND_UP))

        with d.localcontext() as ambient:
            ambient.clear_flags()
            ambient.traps[d.Inexact] = True
            flags = {d.Rounded, d.Inexact}
            self.assertEqual(asyncio.run(main()), [(12, flags), (13, flags)])
            self.assertFalse(raised(ambient))
        self.assertFalse(raised(self.ctx))
