# numkit-py

The standalone PyO3 extension provides numkit decimals, [fixed-point values](#scaled128)
and fractions with Python operators. It exchanges exact values with
the Python standard library and uses numkit's `alloc` feature.
Python tooling is only needed to build or use this extension.

```python
import decimal
from fractions import Fraction
import numkit_py as nk

x = decimal.Decimal("-0.000")
assert nk.Decimal(x).to_decimal().as_tuple() == x.as_tuple()

ctx = nk.Context(decimal.Context(prec=4, rounding=decimal.ROUND_CEILING))
third = nk.Rational(Fraction(1, 3))
result = third.to_decimal(ctx)
assert result.to_decimal() == decimal.Decimal("0.3334")
assert ctx.flags[decimal.Inexact]
assert result.to_rational().to_fraction() == Fraction(1667, 5000)

price = nk.Decimal(decimal.Decimal("19.99"))
with nk.localcontext(prec=6) as ctx:
    assert price * 3 / 7 == decimal.Decimal("8.56714")
    assert ctx.flags[decimal.Inexact]
assert third + 1 == Fraction(4, 3)
```

## Values

- `Rational(fraction)` imports a `fractions.Fraction`. `to_fraction()` exports
  the reduced numerator and positive denominator using Python integers.
  Both directions use integer bytes so even components beyond Python's
  integer string conversion limit can round-trip.
- `Decimal(decimal_value)` imports a `decimal.Decimal`. `to_decimal()` exports
  its sign, digits and exponent as a Python decimal tuple, preserving
  trailing zeros, negative zero, infinities and quiet or signaling NaNs
  with their diagnostic digits. Neither conversion rounds.
- `Decimal.to_rational()` gives the exact numerical value and drops the
  scale and any zero sign. Nonfinite inputs and expansions exceeding the
  native rational conversion limit raise `ValueError`.
- `Rational.to_decimal(ctx)`, `Decimal.round(ctx)` and methods of `ctx`
  apply the supplied numkit context and return a numkit `Decimal`.
  Explicit rounding uses numkit arithmetic. A signaling NaN raises
  `InvalidOperation` and quiets if untrapped. The payload keeps its low
  `precision - clamp` digits, as with decimal arithmetic.

## Scaled128

`Scaled128(coefficient, scale=0)` stores the value
`coefficient × 10**(-scale)`. Both attributes are read-only. The signed
coefficient uses 128 bits and the signed scale uses 32. An integer
coefficient has only one zero, so importing negative zero preserves the
scale and clears the sign. `from_decimal` requires a finite
`decimal.Decimal` whose coefficient and scale fit as supplied, including
trailing zeros. `to_decimal()` exports the stored parts without rounding.

```python
import decimal
import numkit_py as nk

total = nk.Scaled128.from_decimal(decimal.Decimal("12.000"))
with nk.localcontext(rounding=decimal.ROUND_HALF_EVEN, traps=[]) as ctx:
    ctx.clear_flags()
    share = total.div_to(5, 2)
    assert (share.coefficient, share.scale) == (240, 2)
    assert ctx.flags[decimal.Rounded] and not ctx.flags[decimal.Inexact]
    tax = share.mul_div_to(825, 10000, 2)
    assert tax.to_decimal() == decimal.Decimal("0.20")
    assert ctx.flags[decimal.Inexact]
```

Use another `Scaled128` or an integer fitting the coefficient for arithmetic.
Addition and subtraction are exact and prefer the finer scale.
Multiplication prefers the sum of the scales. Division prefers the
dividend scale minus the divisor scale. Both round once to fit.
`rescale(scale)`, `div_to(divisor, scale)` and
`mul_div_to(factor, divisor, scale)` accept an optional final `context`.
They round once at that scale, even if the intermediate product exceeds
128 bits. Operators use the [current context](#current-context).
Only the rounding mode, flags and traps affect arithmetic. Context
precision, exponent limits and clamp do not resize these values.

Changing the numerical value raises `Inexact` and `Rounded`. Removing only
trailing zeros from an exact nonzero value raises `Rounded`. Changing an
exact zero's scale is quiet. Flags are sticky and recorded before traps.
A failed operation has no finite result, so it still raises a built-in
exception if its signal is untrapped.

| Arithmetic failure | Signal and trap | Untrapped exception |
| --- | --- | --- |
| Out of range | `decimal.Overflow` | `OverflowError` |
| Exact sum or difference would lose nonzero digits | `decimal.Inexact` | `ArithmeticError` |
| Nonzero divided by zero | `decimal.DivisionByZero` | `ZeroDivisionError` |
| Zero divided by zero | `decimal.InvalidOperation` | `ValueError` |

Conversion errors, including oversized integer operands, leave flags
unchanged. Comparisons support other `Scaled128` values and integers of
any size. Equal values have equal hashes across scales. Copying and
pickling preserve both parts. Display switches to scientific notation
for extreme scales.

### NumPy ufuncs

Install NumPy separately to use `scaled_ufuncs(context=None)`. It returns
a namespace of NumPy object ufuncs. Inputs broadcast, so the rate and
target scale can vary by entry. For example, apply two fee schedules in
basis points to every price and round each fee once to cents.

```python
import decimal
import numpy as np
import numkit_py as nk

ops = nk.scaled_ufuncs()
D = decimal.Decimal
prices = ops.from_decimal([D("19.99"), D("20.40")])
with nk.localcontext(rounding=decimal.ROUND_HALF_EVEN, traps=[]) as ctx:
    ctx.clear_flags()
    fees = ops.mul_div_to(prices[:, None], [125, 250], 10000, 2)
    assert ops.to_decimal(fees).tolist() == [
        [D("0.25"), D("0.50")],
        [D("0.26"), D("0.51")],
    ]
    assert ctx.flags[decimal.Inexact]
```

| Ufunc | Scalar call at each selected entry |
| --- | --- |
| `from_decimal(x)` | `Scaled128.from_decimal(x)` |
| `to_decimal(x)` | `x.to_decimal()` |
| `rescale(x, scale)` | `x.rescale(scale, context)` |
| `div_to(x, divisor, scale)` | `x.div_to(divisor, scale, context)` |
| `mul_div_to(x, factor, divisor, scale)` | `x.mul_div_to(factor, divisor, scale, context)` |

The first operand must be a `Scaled128` except for `from_decimal`, which
takes a `decimal.Decimal`. Factors and divisors follow the scalar rules.
Scales are signed 32-bit integers. The three arithmetic ufuncs retain an
explicit numkit context by reference, so its flags accumulate. With no
explicit context they look up the current one at each scalar call.
Conversions are exact and independent of the context.

Use `dtype=object` for stored values and any `out` array. Pass an
initialized `out` with `where` to preserve masked positions. Unselected
elements skip the scalar operation. On failure, earlier elements in
NumPy's traversal order may already have written outputs and raised
flags. The order can depend on strides. Use these ufuncs elementwise.

These loops use `numpy.frompyfunc` and call a Python scalar method for
each selected element. Budget for boxed objects and Python dispatch.
The [tests](tests/test_ufuncs.py) run when NumPy is installed in the
wheel's environment. NumPy versions with read-only ufunc docstrings keep
their generated signatures. The factory documents the operands as well.

## Operators

`Decimal` and `Rational` are immutable. They support arithmetic, comparisons,
`hash()`, `bool()`, `int()`, `float()`, `round()`, `math.floor()`, `math.ceil()`,
`math.trunc()`, copying and pickling.

- `Decimal` follows `decimal.Decimal`. Operands can be a numkit `Decimal`,
  a `decimal.Decimal` or an `int`, in either order. The result is a numkit
  `Decimal`, rounded once in the [current context](#current-context). `//`
  and `%` truncate toward zero.
- `Rational` follows `fractions.Fraction`. Operands can be a numkit
  `Rational`, a `Fraction` or an `int`. Arithmetic is exact and uses no
  context. `//` rounds down to an `int`.
- Arithmetic with a `float`, or between a decimal and a fraction, raises
  `TypeError`. Convert one operand first.
- Comparisons are exact between both types and `int`, `float`, `Fraction`
  and `decimal.Decimal`. Equal numbers have equal hashes. As in `decimal`,
  comparing a `Decimal` with a `float` sets `FloatOperation`, and ordering
  a NaN or using a signaling NaN is an invalid operation.
- `str()` gives the text of the standard type. `repr()` shows the
  constructor call.

## Functions

`Decimal` has the methods `sqrt`, `exp`, `ln`, `log10` and `fma`. They take
an optional numkit context and use the current one by default. `Context` has
the same functions, which also accept an `int` or `decimal.Decimal`:

```python
ctx = nk.Context(decimal.Context(prec=30))
assert str(ctx.pi()) == "3.14159265358979323846264338328"
assert str(ctx.sin(1)) == "0.841470984807896506652502321630"
```

| Context methods | Rounding |
| --- | --- |
| `sqrt`, `exp`, `ln`, `log10` | Half to even, like `decimal` |
| `fma`, `pi`, `hypot`, `cbrt`, `exp2`, `expm1`, `log2`, `log1p` | Context mode |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2(y, x)` | Context mode, in radians |
| `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` | Context mode |

Functions outside of `decimal` use the names of the `math` module. They
signal the conditions of the context instead of raising `ValueError`.
`log1p(-1)` signals `DivisionByZero`. `log2(0)` returns `-Infinity` without
a signal, like `ln(0)` in `decimal`. A transcendental
function that needs more than 100,000 working digits raises `OverflowError`.

## Differences from the standard types

- `Decimal ** x` rounds in the direction of the context. Python rounds some
  powers twice, and can return zero for an underflow that rounds up.
  A power of one respects the exponent limits of a clamped context.
- An `exp` or `ln` that rounds up from a subnormal to the least normal number
  signals `Subnormal` and `Underflow`. Python can miss this next to one.
- `pow()` with three arguments raises `TypeError`.
- `Rational ** x` needs an integral exponent. `Fraction` returns a `float`
  for others.
- `Rational + float` raises `TypeError`. `Fraction` returns a `float`.
- The `Decimal` and `Rational` constructors accept only the matching standard type.
- `format()` accepts only an empty format string.

## Contexts

`Context(python_context)` copies a `decimal.Context`. The `precision` and
`rounding` properties describe its working policy. `flags` and `traps`
return snapshots keyed by Python signal classes. `clear_flags()` resets
sticky flags. `to_decimal_context()` returns an independent Python context
including exponent bounds, clamp, capitals, flags and traps.

The adapter supports all eight Python rounding modes. Operations update
all raised flags before throwing the highest-priority enabled decimal
exception. A prior flag alone cannot trigger a trap. Only
comparisons with a `float` set `FloatOperation`.
No operation changes the ambient Python decimal context.

`add`, `subtract`, `multiply`, `divide`, `divide_int`, `remainder`,
`divmod`, `power`, `plus`, `minus`, `abs` and `quantize` work like the
methods of `decimal.Context`. They accept the same operands as the
operators, use this context and set its flags.

The settings of a context never change. `copy()` returns a separate
context with the same flags. Threads can share a context. Its flags then
combine the conditions from all of them.

### Current context

Operators have no context argument, so they use the current numkit context.
It is independent of `decimal.getcontext()`.

- `getcontext()` returns it. Each thread starts from a copy of
  `decimal.DefaultContext` with clear flags.
- `setcontext(ctx)` replaces it with `ctx` itself, not a copy.
- `localcontext(ctx=None, **settings)` makes a copy current inside a `with`
  statement. The settings are the keywords of `decimal.Context`, such as
  `prec`, `rounding` and `traps`. `ctx` can also be a `decimal.Context`.

The current context is a [context variable](https://docs.python.org/3/library/contextvars.html).
An asyncio task starts with the context object of the code that created it.
Use `localcontext()` inside each task or thread to separate their flags.
Python 3.14 also passes the context object to new threads if
`sys.flags.thread_inherit_context` is set, as in free-threaded builds.

Context precision must fit both Python's decimal context and numkit's
`Context::MAX_PRECISION`. The same native indexing bound applies to input
decimal digits. Context exponent limits must be within ±999,999,999,999,999,999.
A stored decimal exponent can extend by another `Context::MAX_PRECISION`
places, subject to Python's own exponent range. Native-only storage exhaustion or lost-digit conditions
raise `OverflowError`. Large integer conversions and high-precision
arithmetic can allocate in proportion to the requested work.

`int()`, `round()` and rational powers raise `OverflowError` for results
beyond about 10,000,000 digits. Decimal comparisons, `hash()`, `//`, `%`
and `**` do not expand large exponents. Operations with many digits release
the GIL.

## PyArrow decimal arrays

`arrow_rescale(array, precision, scale, context=None)` rounds each visible,
nonnull coefficient once to the target scale. It accepts PyArrow
`decimal128` arrays and chunked arrays on little-endian CPUs. Results
preserve nulls and chunk boundaries, including empty chunks. Install
PyArrow separately to use this function. The extension imports it on demand.

```python
import decimal
import numkit_py as nk
import pyarrow as pa

amounts = pa.array(
    [decimal.Decimal("3.505"), None, decimal.Decimal("-2.135")],
    type=pa.decimal128(4, 3),
)
with nk.localcontext(rounding=decimal.ROUND_HALF_EVEN, traps=[]) as ctx:
    ctx.clear_flags()
    cents = nk.arrow_rescale(amounts, 3, 2)
    assert cents.to_pylist() == [decimal.Decimal("3.50"), None, decimal.Decimal("-2.14")]
    assert ctx.flags[decimal.Inexact]
```

Precision is 1 through 38 digits. Scale is a signed 32-bit integer and
can exceed precision. A coefficient of 15 at scale −2 denotes 1,500.
Very large scales can exceed the limits of downstream conversions or
formatting. The kernel uses integer storage throughout and accepts only
the 128-bit Arrow decimal layout.

The supplied numkit context or the [current one](#current-context)
controls rounding, flags and traps. Arrow metadata determines the
result's precision and scale independently of context precision,
exponent limits and clamp. Removing only trailing zeros from a nonzero
value signals `Rounded`. A numerical change signals both `Inexact` and
`Rounded`. Exact zero is quiet. Nulls skip coefficient validation and
arithmetic.

Rows are processed in logical order. A coefficient exceeding its source
precision raises `ValueError`. A result too large for the target signals
`Overflow`. Flags through the first failure stick, including any rounding
at that row. A trapped condition raises the corresponding `decimal`
exception. Without a trap, overflow raises `OverflowError`. These row
errors carry a zero-based `.row` across all chunks, counting nulls and
excluding sliced-away entries. No partial array is returned.

Validation copies windows of at most 4,096 rows into temporary bytes.
At unchanged scale the result shares the original values and validity
buffers at their original offset and retains their owners. A changed
scale writes new buffers starting at offset zero. Keep the source storage
immutable throughout the operation and while a sharing result exists,
including storage exposed through writable aliases.

## Build and test

From this directory with Python 3.10 or later, Rust and a virtual environment
for the build tools, run the following commands. The second virtual
environment receives only the built wheel.

```sh
python -m pip install maturin==1.17.1
maturin build --locked --release --interpreter python --out dist
python -m venv .wheel-test
.wheel-test/bin/python -I -m pip install --no-index --no-deps dist/*.whl
.wheel-test/bin/python -I -m unittest discover -s tests -v
```

To run the [optional Arrow tests](tests/test_arrow.py), install PyArrow
in the wheel's environment and repeat the last command. These tests
were exercised with PyArrow 27.0.0.
