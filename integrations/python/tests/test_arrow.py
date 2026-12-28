"""Optional PyArrow decimal128 interop on the installed wheel."""

import decimal
import gc
import subprocess
import sys
import unittest

import numkit_py as nk

try:
    import pyarrow as pa
except ModuleNotFoundError as error:
    if error.name != "pyarrow":
        raise
    pa = None


class OptionalDependency(unittest.TestCase):
    def test_import_does_not_load_pyarrow(self):
        program = (
            "import sys, numkit_py as nk; "
            "assert callable(nk.arrow_rescale); "
            "assert 'pyarrow' not in sys.modules"
        )
        subprocess.run([sys.executable, "-I", "-c", program], check=True)


def raw(values, precision, scale):
    """Use physical storage, including impossible coefficients in null slots."""
    data = bytearray()
    bits = bytearray((len(values) + 7) // 8)
    for i, coefficient in enumerate(values):
        if coefficient is None:
            coefficient = -(1 << 127)
        else:
            bits[i // 8] |= 1 << (i % 8)
        data.extend(coefficient.to_bytes(16, "little", signed=True))
    return pa.Array.from_buffers(
        pa.decimal128(precision, scale),
        len(values),
        [pa.py_buffer(bits), pa.py_buffer(data)],
    )


def physical(array):
    """Avoid materializing decimal strings at extreme scales."""
    valid, values = array.buffers()
    data = bytes(values)
    coefficients = []
    for i in range(array.offset, array.offset + len(array)):
        if valid is not None and not valid[i // 8] & (1 << (i % 8)):
            coefficients.append(None)
        else:
            word = data[16 * i : 16 * (i + 1)]
            coefficients.append(int.from_bytes(word, "little", signed=True))
    return coefficients


def flags(ctx):
    return {signal for signal, raised in ctx.flags.items() if raised}


@unittest.skipUnless(pa and sys.byteorder == "little", "requires little-endian PyArrow")
class ArrowRescale(unittest.TestCase):
    def setUp(self):
        self.ctx = nk.Context(decimal.Context(traps=[]))

    def test_every_rounding_mode_and_signed_scale(self):
        values = [None, 0, 5, 15, 25, 51, 54, 55, 56, 105, 9999]
        values += [-v for v in values[2:]]
        for source_scale, target_scale in [(4, 3), (0, -1), (-2, -3), (-2, 3)]:
            array = raw(values, 4, source_scale)
            for name in sorted(s for s in dir(decimal) if s.startswith("ROUND_")):
                mode = getattr(decimal, name)
                with self.subTest(mode=mode, scale=source_scale):
                    with decimal.localcontext(prec=40, rounding=mode):
                        expected = [
                            None if v is None else int(
                                decimal.Decimal(v)
                                .scaleb(target_scale - source_scale)
                                .to_integral_value()
                            )
                            for v in values
                        ]
                    with nk.localcontext(
                        prec=1, rounding=mode, Emin=0, Emax=0, traps=[]
                    ) as ctx:
                        ctx.clear_flags()
                        actual = nk.arrow_rescale(array, 10, target_scale)
                        self.assertEqual(actual.type, pa.decimal128(10, target_scale))
                        self.assertEqual(physical(actual), expected)
                        self.assertEqual(
                            flags(ctx),
                            {decimal.Rounded, decimal.Inexact}
                            if target_scale < source_scale else set(),
                        )

    def test_sliced_chunks_and_validation_windows(self):
        values = [None if i % 13 == 0 else i - 5000 for i in range(10017)]
        a = raw(values, 4, 1)
        pieces = [a.slice(13, 0), a.slice(3, 9), a.slice(7, 9981), a.slice(41, 0)]
        source = pa.chunked_array(pieces)
        result = nk.arrow_rescale(source, 5, 2, self.ctx)
        self.assertEqual(result.num_chunks, len(pieces))
        for before, after in zip(pieces, result.iterchunks()):
            self.assertEqual(after.offset, 0)
            self.assertEqual(after.null_count, before.null_count)
            self.assertEqual(
                physical(after),
                [None if x is None else 10 * x for x in physical(before)],
            )
        self.assertEqual(flags(self.ctx), set())

    def test_buffer_lifetime_and_independent_changed_scale(self):
        # Invalid out-of-slice coefficients and null storage are ignored.
        a = raw([10000, 5, -9, None, 2, 10000], 3, 0).slice(1, 4)
        original = [buf.address for buf in a.buffers()]
        same = nk.arrow_rescale(a, 1, 0, self.ctx)
        fresh = nk.arrow_rescale(a, 2, 1, self.ctx)
        self.assertEqual(same.offset, 1)
        self.assertEqual([buf.address for buf in same.buffers()], original)
        for buf, address in zip(fresh.buffers(), original):
            self.assertNotEqual(buf.address, address)
        del a
        gc.collect()
        self.assertEqual(physical(same), [5, -9, None, 2])
        self.assertEqual(physical(fresh), [50, -90, None, 20])

    def test_changed_scale_does_not_depend_on_writable_storage(self):
        data = bytearray((15).to_bytes(16, "little", signed=True))
        a = pa.Array.from_buffers(pa.decimal128(2, -2), 1, [None, pa.py_buffer(data)])
        out = nk.arrow_rescale(a, 4, 0, self.ctx)
        data[0] = 99
        self.assertEqual(physical(out), [1500])
        self.assertEqual(physical(a), [99])

    def test_inconsistent_bitmap(self):
        # Two null bits, but only one declared null.
        a = pa.Array.from_buffers(
            pa.decimal128(3, 0), 4, [pa.py_buffer(bytes([3])), pa.py_buffer(bytes(64))],
            null_count=1,
        )
        for scale in [0, 1]:
            with self.assertRaises(ValueError):
                nk.arrow_rescale(a, 3, scale, self.ctx)

    def test_all_nulls_empty_and_no_bitmap(self):
        ty = pa.decimal128(4, 2)
        empty = pa.chunked_array([], type=ty)
        out = nk.arrow_rescale(empty, 1, -1, self.ctx)
        self.assertEqual(out.num_chunks, 0)
        self.assertEqual(out.type, pa.decimal128(1, -1))
        nulls = pa.nulls(17, type=ty).slice(3)
        out = nk.arrow_rescale(nulls, 1, 38, self.ctx)
        self.assertEqual(out.null_count, 14)
        a = pa.array([decimal.Decimal("0.00")], type=ty)
        self.assertIsNone(a.buffers()[0])
        self.assertEqual(physical(nk.arrow_rescale(a, 1, 0, self.ctx)), [0])
        self.assertEqual(flags(self.ctx), set())

    def test_trailing_zeros_and_explicit_context(self):
        a = raw([120, None, -50], 3, 3)
        with nk.localcontext(traps=[decimal.Rounded]) as current:
            current.clear_flags()
            out = nk.arrow_rescale(a, precision=2, scale=2, context=self.ctx)
            self.assertEqual(physical(out), [12, None, -5])
            self.assertEqual(flags(self.ctx), {decimal.Rounded})
            self.assertEqual(flags(current), set())
            with self.assertRaises(decimal.Rounded) as error:
                nk.arrow_rescale(a, 2, 2)
            self.assertEqual(error.exception.row, 0)
            self.assertEqual(flags(current), {decimal.Rounded})
            nk.arrow_rescale(raw([0], 1, 2), 1, 0)

    def test_first_trap_wins_across_chunks(self):
        pieces = [
            raw([None, 20, 30], 3, 1),
            raw([], 3, 1),
            raw([9999] + [0] * 4096 + [None, -15, 999, 1000], 3, 1).slice(1),
        ]
        with nk.localcontext(traps=[decimal.Inexact, decimal.Overflow]) as ctx:
            ctx.clear_flags()
            with self.assertRaises(decimal.Inexact) as error:
                nk.arrow_rescale(pa.chunked_array(pieces), 1, 0)
            self.assertEqual(error.exception.row, 3 + 4096 + 1)
            self.assertEqual(flags(ctx), {decimal.Rounded, decimal.Inexact})
            # A sticky signal does not retrigger a trap.
            self.assertEqual(physical(nk.arrow_rescale(pieces[0], 1, 0)), [None, 2, 3])

    def test_malformed_input_at_first_visible_row(self):
        for bad in [100, -100, -(1 << 127)]:
            a = raw([999, None, 10, bad, 99], 2, 1).slice(1)
            for scale in [1, 0]:
                self.ctx.clear_flags()
                with self.assertRaises(ValueError) as error:
                    nk.arrow_rescale(a, 3, scale, self.ctx)
                self.assertEqual(error.exception.row, 2)
                expected = {decimal.Rounded} if scale == 0 else set()
                self.assertEqual(flags(self.ctx), expected)

    def test_target_overflow_after_rounding(self):
        a = raw([None, 100, 995], 3, 1)
        cases = [([], OverflowError), ([decimal.Overflow], decimal.Overflow)]
        for traps, failure in cases:
            with nk.localcontext(traps=traps, rounding=decimal.ROUND_HALF_EVEN) as ctx:
                ctx.clear_flags()
                with self.assertRaises(failure) as error:
                    nk.arrow_rescale(a, 2, 0)
                self.assertEqual(error.exception.row, 2)
                self.assertEqual(
                    flags(ctx), {decimal.Overflow, decimal.Inexact, decimal.Rounded}
                )
        with self.assertRaises(OverflowError) as error:
            nk.arrow_rescale(a, 2, 1, self.ctx)
        self.assertEqual(error.exception.row, 1)
        self.assertEqual(flags(self.ctx), {decimal.Overflow})

    def test_signed_scale_extremes_and_max_precision(self):
        lo, hi = -(1 << 31), (1 << 31) - 1
        max_value = 10**38 - 1
        values = [max_value, -max_value, 0, None]
        a = raw(values, 38, hi)
        self.assertEqual(physical(nk.arrow_rescale(a, 38, hi, self.ctx)), values)
        with nk.localcontext(rounding=decimal.ROUND_CEILING, traps=[]):
            self.assertEqual(physical(nk.arrow_rescale(a, 1, lo)), [1, 0, 0, None])
        with self.assertRaises(OverflowError) as error:
            nk.arrow_rescale(raw([None, 0, 1], 1, lo), 38, hi, self.ctx)
        self.assertEqual(error.exception.row, 2)
        self.assertEqual(flags(self.ctx), {decimal.Overflow})

    def test_invalid_arguments(self):
        a = raw([1], 1, 0)
        for p in [0, -1, 39]:
            with self.assertRaises(ValueError):
                nk.arrow_rescale(a, p, 0, self.ctx)
        with self.assertRaises(OverflowError):
            nk.arrow_rescale(a, 1, 1 << 31, self.ctx)
        wrong = [
            None,
            [],
            pa.array([1]),
            pa.chunked_array([[1]]),
            pa.nulls(1, pa.decimal256(1)),
        ]
        for width in ("decimal32", "decimal64"):
            if hasattr(pa, width):
                wrong.append(pa.nulls(1, getattr(pa, width)(1)))
        for array in wrong:
            with self.assertRaises(TypeError):
                nk.arrow_rescale(array, 1, 0, self.ctx)
        self.assertEqual(flags(self.ctx), set())
