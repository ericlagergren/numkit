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

**Available in [numkit-bson](../../integrations/bson/README.md).**
`BsonDecimal` stores a `Bid128` as BSON Decimal128 with every bit intact.
[Tests](../../integrations/bson/tests/corpus.rs) run the MongoDB corpus.

**Available.** [DataFusion](../../integrations/datafusion/README.md)
and [Polars](../../integrations/polars/README.md) expose `round_to` and
`divide_to` with explicit output metadata and rounding. DataFusion uses
Arrow decimal arrays and also supports `multiply_to`. Its SQL tests check
single rounding of products with two 76-digit coefficients.
Polars uses its native 128-bit decimal columns.
The [DataFusion](../../integrations/datafusion/tests/queries.rs) and
[Polars](../../integrations/polars/tests/queries.rs) query suites exercise
null handling, grouping and invalid results. Polars also supports
`multiply_to` with a single rounding even when the full product exceeds
the width of its decimal columns.

**Available in [numkit-avro](../../integrations/avro/README.md).**
`AvroDecimal` handles `bytes` and `fixed` decimals up to 10,000,000 digits and
validates the schema. [Tests](../../integrations/avro/tests/scalar.rs)
compare it with fastavro.

**Proposed.** Check Parquet column round trips, including nulls, sliced
offsets, scale metadata and row-level conversion failures.

## E6 · Arrays and archives

**Available in [numkit-rayon](../../integrations/rayon/README.md).**
For exact sums and dot products on slices, `ParallelReduce` processes
chunks in the current Rayon pool and merges them in input order. The
caller chooses how to finalize the accumulator. The [comparison](../../integrations/rayon/examples/crossover.rs)
measures scheduling and merge costs alongside serial reductions.

**Available in [numkit-arrays](../../integrations/arrays/README.md).**
Enable `ndarray`, `nalgebra` or both. The `CheckedArray` trait checks
matching shapes, combines elements at corresponding coordinates and
returns exact dot accumulators for final rounding. Tests cover
[ndarray views](../../integrations/arrays/tests/ndarray.rs) and
[nalgebra storage](../../integrations/arrays/tests/nalgebra.rs),
including strides, shape errors and cancellation beyond scalar limits.

**Available.** [numkit-archives](../../integrations/archives/README.md)
supports Borsh and rkyv with type-specific payload limits. Deserialize
the numeric field to validate its value after checking the rkyv layout.
[numkit-schemars](../../integrations/schemars/README.md) generates
schemas for quoted decimal and rational strings. The parser still
checks numerical range and exactness.

**Available in [numkit-protobuf](../../integrations/protobuf/README.md).**
`GoogleDecimal` is the `google.type.Decimal` message for prost.
[Tests](../../integrations/protobuf/tests/message.rs) compare it with
Python protobuf and check the documented grammar.

## E7 · Python

**Available in [numkit-py](../../integrations/python/README.md).**
The standalone PyO3 extension provides `Decimal` and `Rational` with
Python operators, comparisons, hashes and pickling, and elementary functions
on a context. It exchanges integer components with
`fractions.Fraction` and tuples with `decimal.Decimal`. Its context copies
precision, the eight Python rounding modes, exponent limits, flags and
traps. Operators use a context variable for each thread or task.
Wheel tests run in an isolated environment. They check
[interchange](../../integrations/python/tests/test_wheel.py),
[operators](../../integrations/python/tests/test_arithmetic.py) and
[functions](../../integrations/python/tests/test_functions.py) against
Python's decimal and fractions modules.

**Available in Rust.** `Compact64`, `Scaled96`, `Scaled128` and `Scaled256`
report `ROUNDED` and `INEXACT` for products, quotients and rescaling.
[Tests](../../crates/numkit/tests/runtime_status.rs) distinguish
discarded trailing zeros from numerical changes across scale limits.

**Available in Python.** [Scaled128](../../integrations/python/README.md#scaled128)
uses signed integer parts and rounds with the explicit or current numkit
context. [Wheel tests](../../integrations/python/tests/test_scaled.py) compare
all eight Python rounding modes, sticky flags, trap priority and failed
operations without a finite result.

## E8 · Trait coverage

[`From` widens BID and DPD words](../../SUPPORT.md#conversion) to every
larger width in either encoding. [Tests](../../crates/numkit/tests/widen_words.rs)
cover all forty combinations, including zero signs and NaN diagnostics.

**Available.** [Serde tuples](../../crates/numkit/tests/composite_serde.rs)
cover intervals, balls, complex and dual values and quadratic surds.
[Settings](../../crates/numkit/tests/settings_serde.rs) validate rounding
modes, status masks and versioned context snapshots.
[Cartesian text](../../crates/numkit/tests/complex_text.rs) pairs
`Complex` display and parsing in the form `(real, imaginary)`.

All five [rational widths](../../crates/numkit/tests/rational_generators.rs)
support `arbitrary`, `proptest` and uniform sampling on a discrete unit
grid with `rand`. [Composite generators](../../crates/numkit/tests/generated_composites.rs)
use `arbitrary` and `proptest` for intervals, balls, complex and dual values.
E3 covers rational identities, arithmetic and conversions. E4 covers ordered keys.

## E9 · Conversions with Rust numbers

**Available for `f32` and `f64`.** Fixed-width decimals and rationals support
[binary conversions](../../SUPPORT.md#converting-binary-floating-point-values)
with `core` alone. Enable `alloc` or `std` for `Decimal`, `Rational`,
`DecimalUint` and `QuadraticSurd`. Conversions start from the exact binary
value. Where rounding is supported, they round to nearest with ties to
even and report exactness.

**Available in [numkit-migrate](../../integrations/migrate/README.md).**
The `rust_decimal` adapter preserves the 96-bit coefficient, scale and
sign of `DotNetDecimal`, including negative zero. The `bigdecimal`
adapter preserves finite decimal coefficients and scales within range.
Exporting negative zero to BigDecimal returns `Inexact`.

**Proposed.** Add directed binary output, shortest round-trip decimal
input and a checked `num-rational` bridge. [R5](ratios.md) already finds
the simplest fraction that rounds to a given float.

## E10 · C

**Available in [numkit-capi](../../integrations/capi/README.md).**
The package builds a static and a shared library with a generated header.
It covers BID arithmetic, elementary functions, comparison, classification
and text. Each floating-point result carries its own conditions.
`Scaled128` provides fixed-point arithmetic with a scale chosen at run time.
The optional `Decimal` interface uses opaque handles that the caller frees.
[C and C++ programs](../../integrations/capi/tests/c.rs) test both libraries
against Python's decimal module, mpmath and exact fractions.

**Proposed.** Add conversion between the formats, exponent limits for
arbitrary precision and a versioned shared library.
