"""Optional object ufuncs over the installed Scaled128 extension."""

import decimal
import gc
import subprocess
import sys
import unittest

import numkit_py as nk

try:
    import numpy as np
except ModuleNotFoundError as error:
    if error.name != "numpy":
        raise
    np = None

D = decimal.Decimal
X = nk.Scaled128


class OptionalNumPy(unittest.TestCase):
    def test_import(self):
        program = (
            "import sys, numkit_py as nk; "
            "assert callable(nk.scaled_ufuncs); "
            "assert 'numpy' not in sys.modules"
        )
        subprocess.run([sys.executable, "-I", "-c", program], check=True)
        if np is None:
            with self.assertRaises(ModuleNotFoundError):
                nk.scaled_ufuncs()


def parts(x):
    return x.coefficient, x.scale


def flags(ctx):
    return {signal for signal, raised in ctx.flags.items() if raised}


@unittest.skipIf(np is None, "requires NumPy")
class ScaledUfuncs(unittest.TestCase):
    def setUp(self):
        self.ctx = nk.Context(decimal.Context(traps=[]))
        self.ops = nk.scaled_ufuncs(self.ctx)

    def test_signatures_and_docs(self):
        for ops in (self.ops, nk.scaled_ufuncs()):
            for name, arity in [
                ("from_decimal", 1),
                ("to_decimal", 1),
                ("rescale", 2),
                ("div_to", 3),
                ("mul_div_to", 4),
            ]:
                fn = getattr(ops, name)
                self.assertIsInstance(fn, np.ufunc)
                self.assertEqual((fn.nin, fn.nout), (arity, 1))
                self.assertEqual(fn.types, ["O" * arity + "->O"])
                self.assertIn(name, fn.__name__)
                self.assertIn(name, fn.__doc__)
                self.assertIn(name, nk.scaled_ufuncs.__doc__)
        with self.assertRaises(TypeError):
            nk.scaled_ufuncs(decimal.Context())

    def test_exact_interchange_and_empty_shapes(self):
        a = np.array([D("-0.000"), D("2.340"), D("-7E+6")], dtype=object)
        stored = self.ops.from_decimal(a[::-1])
        self.assertEqual(stored.dtype, np.dtype(object))
        self.assertEqual(list(map(parts, stored)), [(-7, -6), (2340, 3), (0, 3)])
        back = self.ops.to_decimal(stored[::-1])
        for x, y in zip(back, a):
            self.assertEqual(x.as_tuple(), (y.copy_abs() if not y else y).as_tuple())
        self.assertEqual(self.ops.div_to(stored[:0, None], [1, 2], 0).shape, (0, 2))
        self.assertEqual(flags(self.ctx), set())

    def test_context_at_evaluation_and_binding_lifetime(self):
        ops = nk.scaled_ufuncs()
        with nk.localcontext(rounding=decimal.ROUND_CEILING, traps=[]) as explicit:
            explicit.clear_flags()
            bound = nk.scaled_ufuncs(context=explicit).div_to
        with nk.localcontext(rounding=decimal.ROUND_FLOOR, traps=[]) as current:
            current.clear_flags()
            self.assertEqual(parts(bound(X(1), 3, 2)), (34, 2))
            self.assertEqual(flags(explicit), {decimal.Rounded, decimal.Inexact})
            self.assertEqual(flags(current), set())
            self.assertEqual(parts(ops.div_to(X(1), 3, 2)), (33, 2))
            self.assertEqual(flags(current), {decimal.Rounded, decimal.Inexact})
            del explicit
            gc.collect()
            self.assertEqual(parts(bound(X(1), 3, 2)), (34, 2))
        with nk.localcontext(rounding=decimal.ROUND_UP, traps=[]):
            self.assertEqual(parts(ops.div_to(X(1), 3, 2)), (34, 2))

    def test_broadcasting_matches_scalar_methods_and_signals(self):
        values = np.array([X(105, 2), X(-51, 1), X(16, -1), X(0)], dtype=object)
        scales = np.array([-1, 0, 1, 2], dtype=np.int32)
        factors = np.array([X(10, 1), 3, -7, 5], dtype=object)
        divisors = np.array([2, -3, 5, 1], dtype=np.int64)
        for mode in sorted(s for s in dir(decimal) if s.startswith("ROUND_")):
            ctx = nk.Context(decimal.Context(rounding=getattr(decimal, mode), traps=[]))
            ops = nk.scaled_ufuncs(ctx)
            for name, operands in [
                ("rescale", (scales,)),
                ("div_to", (divisors, scales)),
                ("mul_div_to", (factors, divisors, scales)),
            ]:
                with self.subTest(mode=mode, method=name):
                    ctx.clear_flags()
                    arr = getattr(ops, name)(values[:, None], *operands)
                    self.assertEqual(arr.shape, (4, 4))
                    observed = flags(ctx)
                    ctx.clear_flags()
                    for i, x in enumerate(values):
                        for j in range(len(scales)):
                            args = [
                                item[j] if item.dtype == object else int(item[j])
                                for item in operands
                            ]
                            y = getattr(x, name)(*args, context=ctx)
                            self.assertEqual(parts(arr[i, j]), parts(y))
                    self.assertEqual(flags(ctx), observed)

    def test_masked_broadcasts_against_decimal(self):
        amounts = [D("1.20"), D("1.25"), None, D("-1.05")]
        values = np.empty((4, 1), dtype=object)[::-1]
        values[:, 0] = [None if a is None else X.from_decimal(a) for a in amounts]
        scales = np.array([2, 1, 0, -1], dtype=np.int32)[::-1]
        factors = [3, 1, 9, -1]
        divisors = [2, 0, 1, 4]
        # Neither the invalid input row nor the zero divisor may be visited.
        where = np.zeros((4, 8), dtype=bool)[:, 1::2]
        where[:] = [[1, 0, 1, 0], [0, 0, 1, 1], [0, 0, 0, 0], [1, 0, 1, 1]]
        kept = object()
        for mode in sorted(s for s in dir(decimal) if s.startswith("ROUND_")):
            ctx = nk.Context(decimal.Context(rounding=mode, traps=[]))
            ops = nk.scaled_ufuncs(ctx)
            for name, args in [
                ("rescale", ()),
                ("div_to", (divisors,)),
                ("mul_div_to", (factors, divisors)),
            ]:
                with self.subTest(mode=mode, method=name):
                    backing = np.full((4, 8), kept, dtype=object)
                    out = backing[:, ::-2]
                    ctx.clear_flags()
                    operation = getattr(ops, name)
                    result = operation(values, *args, scales, where=where, out=out)
                    self.assertIs(result, out)
                    self.assertTrue(all(x is kept for x in backing[:, ::2].flat))
                    # These quotients terminate, so only quantize can round.
                    ref = decimal.Context(rounding=mode, traps=[])
                    for i, amount in enumerate(amounts):
                        for j, scale in enumerate(map(int, scales)):
                            if not where[i, j]:
                                self.assertIs(out[i, j], kept)
                                continue
                            exact = amount
                            if name == "mul_div_to":
                                exact = ref.multiply(exact, factors[j])
                            if name != "rescale":
                                exact = ref.divide(exact, divisors[j])
                            rounded = ref.quantize(exact, D((0, (1,), -scale)))
                            coefficient = int(ref.scaleb(rounded, scale))
                            self.assertEqual(parts(out[i, j]), (coefficient, scale))
                    self.assertEqual(flags(ctx), flags(ref))

    def test_masked_trap_and_sticky_flags(self):
        current = nk.scaled_ufuncs()
        values = np.array([None, X(120, 2), X(125, 2)], dtype=object)[:, None]
        where = np.zeros((3, 4), dtype=bool)[:, ::2]
        kept = object()
        with nk.localcontext(traps=[decimal.Inexact, decimal.Rounded]) as ctx:
            ctx.clear_flags()
            for row, signal in [(1, decimal.Rounded), (2, decimal.Inexact)]:
                # One selected element makes this independent of traversal order.
                where[:] = False
                where[row, 0] = True
                backing = np.full((3, 4), kept, dtype=object)
                out = backing[:, ::-2]
                with self.assertRaises(signal):
                    current.div_to(values, [1, 0], 1, where=where, out=out)
                self.assertTrue(all(x is kept for x in backing.flat))
                self.assertEqual(flags(ctx), {decimal.Rounded, signal})
                # The explicit context can round while the current one traps.
                self.ctx.clear_flags()
                self.ops.div_to(values, [1, 0], 1, where=where, out=out)
                self.assertEqual(parts(out[row, 0]), (12, 1))
                self.assertEqual(flags(self.ctx), {decimal.Rounded, signal})
                # An exact operation cannot retrigger a sticky trap.
                current.div_to(values, [1, 0], 2, where=where, out=out)
                self.assertEqual(parts(out[row, 0]), parts(values[row, 0]))
                self.assertEqual(flags(ctx), {decimal.Rounded, signal})

    def test_strided_out_where_and_alias(self):
        x = np.array([X(1), None, X(2), X(3)], dtype=object)
        backing = np.full(8, "kept", dtype=object)
        out = backing[7::-2]
        divisors = np.array([1, 0, 2, 0])
        where = divisors != 0
        result = self.ops.div_to(x, divisors, 0, where=where, out=out)
        self.assertIs(result, out)
        self.assertEqual(list(out), [X(1), "kept", X(1), "kept"])
        self.assertEqual(list(backing[::2]), ["kept"] * 4)
        self.assertEqual(flags(self.ctx), set())
        self.ops.rescale(x, 2, where=where, out=x)
        self.assertIsNone(x[1])
        self.assertEqual(parts(x[0]), (100, 2))
        self.assertEqual(parts(x[2]), (200, 2))
        self.assertEqual(parts(x[3]), (3, 0))

    def test_fused_large_product_and_one_rounding(self):
        large = (1 << 127) - 1
        a = np.array([X(large), X(149)], dtype=object)
        y = self.ops.mul_div_to(a, [large, 1], [large, 100], 0)
        self.assertEqual(list(map(parts, y)), [(large, 0), (1, 0)])
        staged = self.ops.rescale(self.ops.mul_div_to(a[1], 1, 100, 1), 0)
        self.assertEqual(parts(staged), (2, 0))

    def test_scalar_errors_and_traps(self):
        with self.assertRaises(TypeError):
            self.ops.from_decimal([1])
        with self.assertRaises(ValueError):
            self.ops.from_decimal([D("NaN")])
        with self.assertRaises(OverflowError):
            self.ops.rescale([X(1)], 1 << 31)
        self.assertEqual(flags(self.ctx), set())
        with self.assertRaises(ZeroDivisionError):
            self.ops.div_to([X(1)], 0, 1)
        self.assertEqual(flags(self.ctx), {decimal.DivisionByZero})
        ctx = nk.Context(decimal.Context(traps=[decimal.Inexact]))
        ops = nk.scaled_ufuncs(ctx)
        with self.assertRaises(decimal.Inexact):
            ops.rescale([X(15, 1)], 0)
        self.assertEqual(flags(ctx), {decimal.Rounded, decimal.Inexact})
        self.assertEqual(parts(ops.rescale(X(20, 1), 0)), (2, 0))
