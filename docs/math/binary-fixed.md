# Binary fixed point

The [Q formats](../../crates/numkit/src/binary_fixed.rs) store a single
64-bit or 128-bit word. The type parameter `F` specifies the number of fractional
bits. The value of a raw integer `a` is `a / 2^F`. A larger `F` gives
smaller steps and a smaller range. Generic code over `F: u8` uses
`where (): FractionalBits<F>` for a 64-bit word or
`where (): FractionalBits128<F>` for a 128-bit word. The compiler accepts
every width from zero through the word width.

| Format | Least value | Greatest value | Step |
| --- | ---: | ---: | ---: |
| `Q64<0>` | −2^63 | 2^63 − 1 | 1 |
| `Q64<16>` | −2^47 | 2^47 − 2^−16 | 2^−16 |
| `Q64<63>` | −1 | 1 − 2^−63 | 2^−63 |
| `Q64<64>` | −1/2 | 1/2 − 2^−64 | 2^−64 |
| `UQ64<0>` | 0 | 2^64 − 1 | 1 |
| `UQ64<64>` | 0 | 1 − 2^−64 | 2^−64 |
| `Q128<0>` | −2^127 | 2^127 − 1 | 1 |
| `Q128<127>` | −1 | 1 − 2^−127 | 2^−127 |
| `Q128<128>` | −1/2 | 1/2 − 2^−128 | 2^−128 |
| `UQ128<0>` | 0 | 2^128 − 1 | 1 |
| `UQ128<128>` | 0 | 1 − 2^−128 | 2^−128 |

## Arithmetic

For a [measured comparison](../../tools/binary-fixed/README.md) of checked
multiplication and division, see how the wider word changes range, error
and cost at equal fractional precision or equal integer range.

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

The last three methods accept a `Rounding` mode. For 64-bit words the
largest product
is `(2^64 − 1)^2` and the largest shifted magnitude is
`(2^64 − 1) × 2^64`. Both fit in `u128`. Keeping the sign separately
also handles `i64::MIN`. A single quotient and remainder determine
rounding before the output range check.

The [128-bit formats](../../crates/numkit/src/binary_fixed/wide.rs)
keep both halves of a 256-bit product. At F = 128 the high half is
the quotient and the low half is the remainder. A shifted dividend
likewise fits 256 bits. The magnitude stays unsigned until the final
range check, including a possible carry out of the low 128 bits when
rounding. This accommodates both `i128::MIN` and `u128::MAX`. All checked
arithmetic and scale changes work in constant expressions.

For example, multiplying raw 5 by raw 1 in `Q64<1>` gives 2.5 raw units.
`HalfEven` returns raw 2 and `HalfUp` returns raw 3. For `ZeroFiveUp` the
last retained digit is a bit. An inexact even magnitude increments
to an odd one. An odd magnitude stays unchanged.

Overflow, including unsigned subtraction below zero, returns
`ConversionError::Range`. Division by zero returns `DivisionByZero`.
Use `rescale_exact` to reject any value change with `Inexact`.

## Fractions

`Rational128::from(x)` is exact for every 64-bit input. For 128-bit
inputs use `Rational256::from(x)`. Even the denominator 2^128 of a
single raw unit at F = 128 fits. In the other direction `try_from` and
`from_rational_exact` require an exact fit.
`from_rational_round` accepts a mode and reports both `ROUNDED` and
`INEXACT` when the value changes. A negative fraction that rounds to
zero fits an unsigned result. A negative rounded integer does not.

For a numerator `n` and denominator `d`, the raw magnitude before
rounding is `|n| × 2^F / d`. A 128-bit numerator can require 192 bits
after scaling. The [limb divider](../../crates/numkit/src/limbs/long_division.rs)
handles the wide case in fixed storage. The [tests](../../crates/numkit/tests/binary_fixed.rs)
compare full-width ratios with independent 256-bit integer division
and exercise both signs, halfway products, range limits and shifts by 64.

A `Rational256` numerator shifted by 128 can occupy 384 bits. Divide
in fixed storage and compare the remainder with its complement before
rounding. The [128-bit tests](../../crates/numkit/tests/binary_fixed128.rs)
use an independent 512-bit integer reference for all ten modes. To change
word width at equal F and signedness, use `From` to widen and `TryFrom`
to check that the original raw word fits a narrower destination.

## Decimal conversion

The 21 signed bounded decimal formats have `to_q64_round::<F>` and
`to_uq64_round::<F>`. Both return the binary result and its status.
Use `to_q64_exact` or `to_uq64_exact` to reject rounding. Signed zeros
map to one raw zero. Converting 0.1 to `Q64<8>` with `HalfEven`
returns raw 26 because 0.1 × 256 = 25.6. Its exact decimal value is
0.1015625. Use `from_q64_round` or `from_uq64_round` on the destination
decimal type to select decimal rounding. These conversions work in
constant expressions and require only `core`.

The [conversion code](../../crates/numkit/src/binary_fixed/decimal.rs)
shifts the decimal coefficient left by F bits before rounding to the
nearest or directed integer. All modes use the binary low bit. The
range check uses the rounded integer. This lets a negative value round
to unsigned zero. In the opposite direction first cancel powers of two
until an integer or an odd numerator remains. For k remaining fractional
bits, multiply by 5ᵏ at decimal exponent −k. The result fits in 213 bits
before decimal rounding even for a full-width unsigned word.

With `alloc`, use the same `to_*` methods on `Decimal` and
`Decimal::from(q)` to recover the exact terminating decimal. All binary
grid points and midpoints through F = 64 are multiples of 10⁻⁶⁵.
Keeping 65 fractional decimal digits and a flag for any nonzero tail
therefore suffices even for long inputs. The [tests](../../crates/numkit/tests/q_decimal.rs)
exercise all ten rounding modes against rational arithmetic and check
the midpoint 2⁻⁶⁵ with perturbations of ±10⁻¹⁰⁰⁰⁰.
