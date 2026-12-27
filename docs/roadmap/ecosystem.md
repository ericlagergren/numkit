# Rust and external systems

[Roadmap](README.md) · [Feature reference](../../SUPPORT.md#cargo-features) · [Rational kernels](ratios.md)

## E1 · Rational serialization and iterators

**Available.** [Serde](../../crates/numkit/src/rational/integrations.rs) uses reduced
fraction strings and one [binary format](../../SUPPORT.md#rational-serialization)
across the five widths. Bounded types use stack storage. Text normalizes
input while binary decoding rejects unreduced or nonminimal fields.
`Rational` supports owned and borrowed `Sum` and `Product`, including
the empty identities.

Run [integration tests](../../crates/numkit/tests/rational_integrations.rs) separately
with `serde`, `alloc` and both. Include cross-width fixtures and components
over 1,000 bits. Check the library alone with `serde` to isolate feature
requirements from development dependencies.

## E2 · Decimal input and recurring digits

**Available across all five widths.** [Decimal parsing](../../crates/numkit/src/rational/text/parse.rs)
has its own entry points so the fraction syntax remains stable.
`parse_decimal("1.25e-3")` gives 1/800 and `parse_decimal("-0.1(6)")` gives
−1/6. The bounded types reduce a 512-bit fraction before narrowing.

`parse_decimal_with_limit` bounds both total input digits and mantissa
digits plus the absolute exponent. Leading zeros and the entire repeating
block count. For example, `1.2(3)e-03` requires a budget of six. Both
parsers cap work at 154 digits on bounded widths and `MAX_PRECISION`
on `Rational`, even for zero.

`decimal_digits` streams the fractional part of the absolute value.
Limit recurring expansions with `take`. With `alloc`,
`Rational::to_repeating_decimal` follows the first periodic remainder
until it returns. It counts the leading zero of `0.1(6)` toward the
three-digit budget and returns `Range` if the full answer cannot fit.
[Tests](../../crates/numkit/tests/rational_text.rs) cover long periods,
invalid cycles, promoted inputs and exponent limits.

[Display adapters](../../crates/numkit/src/rational/text/format.rs) accept
`(places, mode)` and round once. At two fractional places under half-even,
1/6 yields `0.17` with `fixed`, `1.67E-1` with `scientific` and `16.67%`
with `percent`. Negative inputs retain their sign when rounded to zero.
Width and alignment apply to the entire result. Formatter precision
cannot round it again.

Bounded display allows up to 154 fractional places and 154 coefficient
digits before a rounding carry. Scientific notation reserves one leading
digit. On `Rational`, `MAX_PRECISION` bounds both the rounded coefficient
length and the required scale or precision. The latter is `places` for
fixed, `places + 2` for percent and `places + 1` for scientific.
Exceeding a limit returns `ConversionError::Range`.

Run `cargo test --locked --test rational_digits --test rational_display`
for the allocation-free paths. Repeat with `--features alloc` to compare
all ten modes against `Rational` at the component limits.

## E3 · Literals and Rust traits

**Available.** `rat!(-2 / 3 as Rational64)` checks both components at
compile time before reduction. The four bounded types use only `core`.
With `alloc`, `Rational` literals accept an `i128` numerator and positive
`u128` denominator. Enable `num-traits` for the [generic arithmetic,
identity and conversion traits](../../SUPPORT.md#integrations). `MulAdd` on
`Rational` is exact.
[Tests](../../crates/numkit/tests/rational_literal.rs) cover signed
minima, constant identities and cancellation of large products with
owned and borrowed operands. Further tests compare the
[decimal](../../crates/numkit/tests/num_traits_ops.rs) and
[rational](../../crates/numkit/tests/rational_num_traits.rs) traits with the
operators at every width.

Binary serialization uses [R2](ratios.md) component views to avoid
cloning promoted integers. The allocation counter compares component
extraction with cloning across storage transitions.

`Fixed*` and `Numeric` do not implement `One`, because a scale that cannot
represent one would have to panic.

**Proposed.** Decide whether BID and DPD should implement `Float`,
`FloatCore` or `Real`. In the first two, `integer_decode` returns a 64-bit
significand and a binary exponent. All three require `NumCast` and `Copy`,
which excludes `Decimal`. `FloatConst` makes no binary assumption.

## E4 · Ordered floating-point keys

**Available as [`Finite` and `Total`](../../crates/numkit/src/ordered.rs).** The first
rejects nonfinite values and treats 1 and 1.00 as equal. The second
uses representation order, including zero signs and NaN diagnostics.
[Key tests](../../crates/numkit/tests/ordered.rs) cover equality, order, hashes and
redundant encodings. Both wrappers support `HashMap` and `BTreeMap` lookup.
With `serde`, both use the underlying decimal wire format. Decoding a
`Finite<T>` rejects infinities and NaNs in both text and binary input.

## E5 · Databases and columns

**Available in [numkit-arrow](../../integrations/arrow/README.md).** The
standalone adapter converts nullable Decimal32, Decimal64, Decimal128
and Decimal256 arrays at signed scales. It checks the schema and reports
the first failing row relative to the input slice. [Array tests](../../integrations/arrow/tests/arrays.rs)
compare Arrow record batches with the [scalar codec](../../crates/numkit/src/fixed/arrow.rs).
The [benchmark](../../integrations/arrow/benches/columns.rs) includes allocation.

**Available in [numkit-mysql](../../integrations/mysql/README.md).**
`MysqlDecimal<P, S>` enforces the column precision and scale for SQLx
and Diesel. Rescaling must be exact. Use `Option` for nullable columns.

**Proposed.** Test [DataFusion functions](https://github.com/ericlagergren/numkit/pull/432)
and [Polars expressions](https://github.com/ericlagergren/numkit/pull/440)
in queries that exercise result metadata, nulls, grouping and overflow.

## E6 · Arrays and archives

**Available in [numkit-arrays](../../integrations/arrays/README.md).**
Enable `ndarray`, `nalgebra` or both. The `CheckedArray` trait checks
matching shapes, combines elements at corresponding coordinates and
returns exact dot accumulators for final rounding. Tests cover
[ndarray views](../../integrations/arrays/tests/ndarray.rs) and
[nalgebra storage](../../integrations/arrays/tests/nalgebra.rs),
including strides, shape errors and cancellation beyond scalar limits.

**Proposed.** Keep [Borsh](https://github.com/ericlagergren/numkit/pull/431),
[rkyv](https://github.com/ericlagergren/numkit/pull/433) and
[Schemars](https://github.com/ericlagergren/numkit/pull/439) optional.
Check archived invariants, corrupt inputs, golden bytes and JSON schema
examples. Keep private heap layouts out of wire contracts.

## E7 · Python

**Available in [numkit-py](../../integrations/python/README.md).**
The standalone PyO3 extension exchanges integer components with
`fractions.Fraction` and tuples with `decimal.Decimal`. Its context copies
precision, the eight Python rounding modes, exponent limits, flags and
traps. [Wheel tests](../../integrations/python/tests/test_wheel.py) check
signed zeros, NaN diagnostics, large integers and arithmetic against
Python's decimal module in an isolated environment.

## E8 · Trait coverage

[`From` widens BID and DPD words](../../SUPPORT.md#conversion) to every
larger width in either encoding. [Tests](../../crates/numkit/tests/widen_words.rs)
cover all forty combinations, including zero signs and NaN diagnostics.

**Proposed.** The scalar decimals have most integrations. The types built
on them need additional coverage. The checklist includes existing
implementations such as Serde for `Finite` and `Total` in E4.

| Traits | Types to check | What to check |
| --- | --- | --- |
| Serde | `Status`, `Rounding`, `Context` | Validate masks, modes and context limits on input. |
| `arbitrary`, `proptest`, `rand` | All five rational widths. The first two also on intervals and pairs | Generate reduced fractions with wide, shared and extreme components. Define the distribution before adding `rand`. |
| `Display` | `Complex` | Agree with a parser before fixing the format. |

[Serde tuples](../../SUPPORT.md#serde-representation) cover `Interval`,
`Ball`, `Complex`, `Dual` and `QuadraticSurd`. E4 covers the key wrappers.

`num-traits` for rationals is part of E3.

## E9 · Conversions with Rust numbers

**Available for `f32` and `f64`.** Fixed-width decimals and rationals support
[binary conversions](../../SUPPORT.md#converting-binary-floating-point-values)
with `core` alone. Enable `alloc` or `std` for `Decimal`, `Rational`,
`DecimalUint` and `QuadraticSurd`. Conversions start from the exact binary
value. Where rounding is supported, they round to nearest with ties to
even and report exactness.

Proposed additions take a rounding mode and convert from the shortest
decimal that round-trips, as [R5](ratios.md) already does for fractions.

Offer optional conversions with `rust_decimal` and `bigdecimal` to ease
migration. `rust_decimal` shares the 96-bit coefficient and 0 to 28 scale of
`DotNetDecimal`, so that pair should be exact both ways. Test extreme
coefficients, every scale, negative zero and `bigdecimal` exponents beyond
the destination.
