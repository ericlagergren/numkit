# Binary fixed point

The [Q formats](../../crates/numkit/src/binary_fixed.rs) store a single
64-bit word. The type parameter `F` specifies the number of fractional
bits. The value of a raw integer `a` is `a / 2^F`. A larger `F` gives
smaller steps and a smaller range. Generic code over `F: u8` uses
`where (): FractionalBits<F>`. The compiler accepts every width from
0 through 64.

| Format | Least value | Greatest value | Step |
| --- | ---: | ---: | ---: |
| `Q64<0>` | −2^63 | 2^63 − 1 | 1 |
| `Q64<16>` | −2^47 | 2^47 − 2^−16 | 2^−16 |
| `Q64<63>` | −1 | 1 − 2^−63 | 2^−63 |
| `Q64<64>` | −1/2 | 1/2 − 2^−64 | 2^−64 |
| `UQ64<0>` | 0 | 2^64 − 1 | 1 |
| `UQ64<64>` | 0 | 1 − 2^−64 | 2^−64 |

## Arithmetic

Both inputs have the same type. The result stays in that type unless
you explicitly rescale. For raw integers `a` and `b`, the unrounded
output word is

| Method | Raw result |
| --- | --- |
| `checked_add` | a + b |
| `checked_sub` | a − b |
| `checked_mul` | a × b / 2^F |
| `checked_div` | a × 2^F / b |
| `checked_rescale::<G>` | a × 2^G / 2^F |

The last three methods accept a `Rounding` mode. The largest product
is `(2^64 − 1)^2` and the largest shifted magnitude is
`(2^64 − 1) × 2^64`. Both fit in `u128`. Keeping the sign separately
also handles `i64::MIN`. A single quotient and remainder determine
rounding before the output range check.

For example, multiplying raw 5 by raw 1 in `Q64<1>` gives 2.5 raw units.
`HalfEven` returns raw 2 and `HalfUp` returns raw 3. For `ZeroFiveUp` the
last retained digit is a bit. An inexact even magnitude increments
to an odd one. An odd magnitude stays unchanged.

Overflow, including unsigned subtraction below zero, returns
`ConversionError::Range`. Division by zero returns `DivisionByZero`.
Use `rescale_exact` to reject any value change with `Inexact`.

## Fractions

`Rational128::from(x)` is exact for every word and width. In the other
direction `try_from` and `from_rational_exact` require an exact fit.
`from_rational_round` accepts a mode and reports both `ROUNDED` and
`INEXACT` when the value changes. A negative fraction that rounds to
zero fits an unsigned result. A negative rounded integer does not.

For a numerator `n` and denominator `d`, the raw magnitude before
rounding is `|n| × 2^F / d`. A 128-bit numerator can require 192 bits
after scaling. The [limb divider](../../crates/numkit/src/limbs/long_division.rs)
handles the wide case in fixed storage. The [tests](../../crates/numkit/tests/binary_fixed.rs)
compare full-width ratios with independent 256-bit integer division
and exercise both signs, halfway products, range limits and shifts by 64.
