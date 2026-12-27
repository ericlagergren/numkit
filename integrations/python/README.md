# numkit-py

The standalone PyO3 extension exchanges exact values with the Python
standard library. It uses numkit's `alloc` feature. Python tooling is only
needed to build or use this extension.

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
- `Rational.to_decimal(ctx)`, `Decimal.round(ctx)` and `ctx.divide(a, b)`
  apply the supplied numkit context and return a numkit `Decimal`.
  Explicit rounding uses numkit arithmetic. A signaling NaN raises
  `InvalidOperation` and quiets if untrapped. The payload keeps its low
  `precision - clamp` digits, as with decimal arithmetic.

## Contexts

`Context(python_context)` copies a `decimal.Context`. The `precision` and
`rounding` properties describe its working policy. `flags` and `traps`
return snapshots keyed by Python signal classes. `clear_flags()` resets
sticky flags. `to_decimal_context()` returns an independent Python context
including exponent bounds, clamp, capitals, flags and traps.

The adapter supports all eight Python rounding modes. Operations update
all raised flags before throwing the highest-priority enabled decimal
exception. A prior flag alone cannot trigger a trap. Python's
`FloatOperation` setting round-trips unchanged until flags are cleared.
No operation changes the ambient Python decimal context.

The extension accepts context precision from 1 to 10,000,000 and at most
10,000,000 input decimal digits. Context exponent limits must be within
±999,999,999,999,999,999. A stored decimal exponent can extend by another
10,000,000 places. Native-only storage exhaustion or lost-digit conditions
raise `OverflowError`. Large integer conversions and high-precision
arithmetic can allocate in proportion to the requested work.

## Build and test

From this directory with Python 3.10 or later, Rust and a virtual environment
for the build tools, run the following commands. The second virtual
environment receives only the built wheel.

```sh
python -m pip install maturin==1.17.1
maturin build --locked --release --interpreter python --out dist
python -m venv .wheel-test
.wheel-test/bin/python -I -m pip install --no-index --no-deps dist/*.whl
.wheel-test/bin/python -I tests/test_wheel.py -v
```
