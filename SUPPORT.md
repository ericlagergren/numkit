# numkit reference

Start with the [guides](docs/guides/README.md) for worked examples.
See the [evidence matrix](docs/roadmap/evidence.md) for the scope of proofs and tests.

A *bounded* decimal uses a fixed amount of storage. This includes decimal
floating-point words. *Scale* counts decimal places. *Precision* limits
the number of coefficient digits. For example, 12.300 has scale 3,
exponent −3 and a five-digit coefficient, 12300. Its *quantum* is the value
of its last place, 0.001.

| Task | Where to look |
| --- | --- |
| Choose a type or build | [Numeric types](#numeric-types) · [Cargo features](#cargo-features) |
| Validate and transform input | [Parsing](#auditing-decimal-input) · [Conversion](#conversion) · [Batches](#batch-arithmetic) |
| Decide how to handle rounding | [Arithmetic](#operators-rounding-and-formats) · [Contexts](#arbitrary-precision-and-context) · [GDA](#general-decimal-arithmetic) |
| Keep more information | [Rationals](#rational-arithmetic) · [Intervals](#closed-intervals) · [Composite types](#composite-types) |
| Calculate across observations | [Reductions](#finite-slice-reductions) · [Streaming](#streaming-accumulation) · [Statistics](#centered-statistics) |
| Write a numerical algorithm | [Traits](#shared-arithmetic) · [Polynomials and samples](#polynomials-and-samples) · [Functions](#directed-elementary-functions) · [Const calls](#constant-evaluation) |
| Exchange values | [Scalar codecs](#interchange-with-other-systems) · [Serde](#serde-representation) · [JSON](#json-numbers) |
| Budget storage | [Decimal256](#decimal256-resource-bounds) · [Radian reduction](#large-radian-arguments) · [Verification](VERIFICATION.md) |

## Numeric types

### Floating point

A floating-point word carries a coefficient, sign and exponent. BID and DPD
differ in how they encode the coefficient. Use IEEE 754 widths 32, 64 or
128 for standard interchange. The 96- and 256-bit widths are extensions.

| BID | Alias | DPD | Digits | Normal adjusted exponent |
| --- | --- | --- | ---: | ---: |
| `Bid32` | `d32` | `Dpd32` | 7 | −95 … 96 |
| `Bid64` | `d64` | `Dpd64` | 16 | −383 … 384 |
| `Bid96` | `d96` | `Dpd96` | 25 | −1,535 … 1,536 |
| `Bid128` | `d128` | `Dpd128` | 34 | −6,143 … 6,144 |
| `Bid256` | `d256` | `Dpd256` | 70 | −1,572,863 … 1,572,864 |

The adjusted exponent locates the leading digit of a nonzero value. The
stored exponent locates the last digit. Subnormal values extend below the
normal range at reduced precision.

With `apd`, [`Decimal`](crates/numkit/src/decimal/mod.rs) stores a sign, an `i64` exponent
and a magnitude. Magnitudes through `u128::MAX` fit inline. Larger ones use
[little-endian base-10¹⁹ words](crates/numkit/src/coeff.rs). Use `coefficient_limbs` for
a borrowed view and `DecimalUint` to move a coefficient without changing
radix. `numkit::BigInt` and `numkit::BigUint` re-export the binary integer
types from `num-bigint` 0.5 for conversions and ratios.

All decimal floats admit signed zero, infinities and quiet or signaling
NaNs. Numerical comparison ignores trailing zeros and leaves NaNs unordered.
Use `total_cmp` to distinguish signs of zero, exponents and NaN diagnostics.

With the `num-traits` feature, BID and DPD implement
`num_traits::float::TotalOrder`. With `apd`, this also covers `Decimal`,
including custom allocators. For positive representations, equal finite
values sort by increasing exponent, including zeros. Infinity precedes
signaling NaNs, then quiet NaNs. Within each NaN kind the smaller payload
comes first. Negative representations precede positive ones and reverse
these comparisons. Redundant encodings tie with their canonical forms.
Generic code that requires both `Classify` and `TotalOrder` can
disambiguate the two methods with `TotalOrder::total_cmp(&x, &y)`.

On BID and DPD words, `payload()` returns the NaN diagnostic as an unsigned
integer in the format's native word type, including `Bits96` and `Bits256`.
It returns `None` for finite values and infinities. Use `NAN.with_payload(n)`
or `SNAN.with_payload(n)` to set a diagnostic. This operation canonicalizes
the encoding and preserves the sign and signaling bit. It rejects non-NaNs
and values above `MAX_PAYLOAD` (one fewer digit than the format precision).
See the [word tests](crates/numkit/tests/nan_payload.rs).

### Binary fixed point

The [binary fixed-point module](crates/numkit/src/binary_fixed.rs) provides
signed `Q64<F>` and `Q128<F>` and unsigned `UQ64<F>` and `UQ128<F>`.
One raw unit is `2^(-F)`, with F ranging from zero to the word width.
All support checked arithmetic and rescaling using only `core`. The
64-bit types embed exactly into `Rational128` and the 128-bit types
into `Rational256`. All 21 bounded decimal formats round directly to and
from both widths. With `apd`, `Decimal::from(q)` preserves the entire
terminating expansion. See the [ranges, rounding rules and conversion
timings](docs/math/binary-fixed.md).

### Fixed point

The stored integer `n` stands for `n × 10^(-S)`. At scale −3 each unit is a
thousand. All [fixed-point types](crates/numkit/src/fixed/mod.rs) support numerical
`Eq`, `Ord` and `Hash`.

| Type | Coefficient | Scale | Bytes |
| --- | --- | --- | ---: |
| `Fixed32<S>`, `Fixed64<S>`, `Fixed96<S>`, `Fixed128<S>`, `Fixed256<S>` | Signed, width in bits given by the name | `i16` in the type | 4, 8, 12, 16, 32 |
| [`BigFixed<S>`](crates/numkit/src/fixed/big.rs) with `apd` | Signed, up to `Context::MAX_PRECISION` decimal digits | `i16` in the type | Variable |
| `Numeric<P, S>` | Signed, 1 to 76 decimal digits | `i16` in the type | 1 to 32 |
| `Compact64` | Signed 56 bits | `i8` per value | 8 |
| `Scaled96`, `Scaled128`, `Scaled256` | Signed 96, 128 or 256 bits | `i32` per value | 16, 20, 36 |
| `DotNetDecimal` | Unsigned 96 bits with a separate sign | 0 to 28 per value | 16 |

- `BigFixed` keeps a fixed exponent and grows beyond 256 bits. Use
  `from_raw` and `raw` for a signed `BigInt` coefficient and `as_decimal`
  for a borrowed decimal value. The [prototype](docs/math/big-fixed.md)
  supports checked arithmetic and exact or rounded scale changes.
- `Fixed96::from_raw` checks an `i128`. `Fixed256::raw` exposes four
  little-endian two's-complement words. `from_i128` sign-extends a raw integer.
- `Numeric` uses the minimum whole bytes for the declared precision.
  `raw` sign-extends to four words and `into_fixed` returns `Fixed256<S>`.
  Keep the compact layout private. Generic functions need
  `where (): NumericPrecision<P>`. The precision check follows rounding.
- `Compact64` puts the scale in the low byte. All bit patterns are valid.
  `DotNetDecimal` uses the [four .NET words](https://learn.microsoft.com/dotnet/api/System.Decimal.GetBits)
  and preserves the sign of zero.

### Unsigned fixed-point prototypes

[`UFixed64<S>` and `UFixed128<S>`](crates/numkit/src/fixed/unsigned.rs) store
a `u64` or `u128` in units of `10^(-S)`.
[`UFixed256<S>`](crates/numkit/src/fixed/unsigned/wide.rs) uses four
unsigned `u64` words, least significant first. The top bit contributes to
the magnitude at every width. All three support checked arithmetic,
mixed scales, `Convert`, integer conversion,
parsing and display in `core`. Negative nonzero inputs and subtraction
below zero return `Range`. Ordinary conversion accepts negative zero.
`parse_quantum` requires the stored sign and exponent to match.
Rounded results can underflow to zero. The exact methods reject lost digits
with `Inexact`. See the [native boundary tests](crates/numkit/tests/unsigned_fixed.rs)
and [full-width tests](crates/numkit/tests/unsigned_fixed256.rs).

For a proportional payout, `balance.checked_mul_div_to(held, total, mode)`
retains all 512 product bits before division. The
[unsigned storage guide](docs/math/unsigned-fixed.md) covers the rounding
boundaries and measured cost.

These prototypes are separate from the 21 formats with the full decimal
trait suite. They omit arithmetic operators, elementary functions, reductions
and adapter integration.

[`UScaled128`](crates/numkit/src/fixed/uscaled.rs) carries a signed 32-bit
scale beside an unsigned 128-bit coefficient in 20 bytes. Use it when
decimal places vary between records. Compare the exact stored pairs via
`coefficient()` and `scale()`. Equality and hashing compare numerical
values. The same prototype limits apply. See the
[scale rules and trade settlement example](docs/math/unsigned-runtime.md).

## Cargo features

The [manifest](crates/numkit/Cargo.toml) enables no features by default. All 21 bounded
decimal types, raw DPD, the four bounded rational types and the generic
decimal traits work with `core`. Cargo combines feature requests. Inspect
`cargo tree -e features` in your application or build the
[standalone client](tools/noalloc) to check allocator requirements.

| Feature | Adds |
| --- | --- |
| `alloc` | Heap-backed operations on fixed-width and IEEE types (`Fixed*::allocate`, `FloatExpansion`, `reverse`, adaptive FFT scratch) without arbitrary-precision dependencies |
| `apd` | `alloc`, `Decimal`, `Context`, `BigFixed`, `DecimalUint`, `FloatContext`, `Interval<Decimal>`, `Ball<Decimal>` and core elementary `Context` math |
| `apr` | `alloc`, `Rational`, rational reductions and moments, `QuadraticSurd`, `Biquadratic`, `Quaternion` and `Octonion` |
| `apb` | `apd`, `apr` and arbitrary-precision [`binary::Float`](#binary-floating-point) |
| `special` | `apd`, `apr`, higher special functions, `polygamma`, `tanh_sinh` and `clenshaw_curtis` |
| `poly` | `apd`, `apr`, `RationalPolynomial`, `AlgebraicReal` and real/complex root isolation |
| `solve` | `apd`, `apr`, root finding, minimization, L-BFGS, ODEs, quadrature, orthogonal polynomials and splines |
| `stats` | `special`, `discrete` (`Binomial`), `inference`, `rank`, `kalman` and continuous sampling |
| `real` | `apb`, `special`, `stats` and [certified real enclosures](docs/real/README.md) |
| `std` | `alloc` and standard-library support in any enabled integer dependencies |
| `large-dpd-tables` | Two extra decode tables totaling 8 KiB for DPD64, DPD96, DPD128 and DPD256 |
| `serde` | [Strings and binary encodings](#serde-representation) for enabled decimal and rational types |
| `serde_json` | [JSON number adapters](#json-numbers), `serde` and `alloc` |
| `postgres-types`, `diesel`, `sqlx` | PostgreSQL NUMERIC through the chosen driver, each enabling `std` |
| `num-traits` | [Identities, signs, bounds, checked arithmetic, powers and primitive conversions](#integrations) for decimals and rationals, plus `FloatConst` for BID and DPD and `TotalOrder` for decimal floats |
| `arbitrary`, `proptest` | Input generators for fuzzing and property tests |
| `rand` | Uniform unit intervals for BID/DPD and rationals, ranges for `Fixed*` and `Numeric`, [`Pcg32` adapter](#reproducible-simulation-sampling) |
| `bytemuck`, `ctutils`, `zeroize` | Layout, selection and clearing traits for [specific formats](#integrations) |

## Reproducible simulation sampling

[`sampling::Pcg32`](crates/numkit/src/sampling.rs) implements PCG XSH RR
64/32 with explicit seed and stream selection. The raw stream and discrete
methods work with core alone and never allocate. Use the generator
only for deterministic simulations. It is unsuitable for secrets,
tokens or other security-sensitive data.

Call `Pcg32::new(seed, stream)` with any 64-bit seed and a 63-bit stream.
The odd increment is 2·stream + 1. Start from zero, step once, add the
seed modulo 2⁶⁴ and step again. Both initialization outputs are discarded.
The [PCG reference example](https://www.pcg-random.org/using-pcg-c-basic.html)
uses (42, 54). Its first six hexadecimal words are

```text
a15c02b7 7b47f409 ba1d3330 83d2f293 bfa4784b cbed606e
```

The following rules let a run replay the same draws on different hosts.

| Operation | Raw 32-bit words consumed |
| --- | --- |
| `next_u32()` | One |
| `next_u64()` | Two, low word first |
| `fill_bytes(dst)` | ⌈len/4⌉, little-endian, dropping unused final bytes |
| `unit()` | One, returning the reduced `Rational64` value word/2³² |
| `sample_below(m)` | One or more, including exactly one for m = 1 |
| `bernoulli(n, d)` | None at probabilities zero and one, otherwise the count for `sample_below(d)` |

For a nonzero bound m, reject words below 2³² mod m before taking the
remainder. The accepted interval contains a whole number of blocks of
m consecutive words. Every residue has the same number of preimages.
Under the independent uniform word model, the expected number of draws
is less than two. The retry count is variable. Bernoulli sampling uses
the given denominator even when the fraction can be reduced.

An empty fill or invalid argument leaves the stream unchanged. Cloning
duplicates the current position. `advance(delta)` skips raw words in
at most 64 iterations, following the 2⁶⁴-step cycle. Record the seed,
stream and call sequence to replay a run. Distinct streams do not imply
statistical independence. The optional `rand` adapter implements
`TryRng` with infallible word and byte methods. Pin external distributions
separately if their consumption must also be reproducible.

### Wishart sampling

With `stats`, [`Pcg32::wishart_cholesky`](crates/numkit/src/sampling/continuous/multivariate/wishart.rs)
takes a dimension d, degrees of freedom df, a lower factor L and
the requested number of significant digits. L is the Cholesky
factor of the **scale** V = L Lᵀ. Both L and the returned factor B
use d×d row-major storage with positive diagonal and explicit zeros
above it. B represents a draw X = B Bᵀ. This keeps X positive
definite in exact arithmetic. Under the ideal continuous law
the mean of X is df V.

Bartlett's construction forms B = L A. Row i of A, numbering from
zero, takes i standard normals followed by the square root of a
gamma draw with shape (df−i)/2 and scale 2. A successful factor
consumes d(d+1) words. All draws use the finite midpoint grid,
which limits tail coverage. An error leaves the stream unchanged.

Choose a positive dimension and precision, with d−1 < df. The
sampler computes each shape (df−i)/2 exactly. The inverse solvers,
destination range and available workspace determine which draws can
be certified.

Directed brackets enclose the normal scores and the square roots of
the gamma quantiles. Exact dot products of these bounds enclose each
entry of B. Refinement continues until both bounds round to the same
nearest-even value. An unresolved entry returns `Range` for the whole
factor. Each pass takes O(d³) products and stores O(d²) decimal values.

[Tests](crates/numkit/tests/sampling/wishart.rs) compare
[dense reference factors](crates/numkit/tests/sampling/wishart.txt)
obtained by independent inverse evaluations followed by Cholesky
factorization of the full X. They also check replay, the degree
boundary and cancellation in a late product.

### Multivariate normal sampling

With `stats`, [`Pcg32::multivariate_normal`](crates/numkit/src/sampling/continuous/multivariate.rs)
takes a mean vector, the **lower Cholesky factor** L and a significant
digit precision. Supply at least one coordinate and the full square factor
in row-major order, including zeros above the diagonal. The diagonal
must be positive. Precompute the factor once and reuse it for multiple
draws. The target covariance is L Lᵀ. For example, the factor
`[2,0,-1,3]` gives variances 4 and 10 and covariance −2.

The transform is μ + Lz. Each standard score in z uses the same
discrete midpoint grid as the scalar normal method. The ideal normal
law assumes independent uniforms. Finite simulation words limit the
tails and do not guarantee independence. Each vector consumes two
raw words per coordinate in order. An error advances none.

The normal inverse seed limit and available workspace determine how
far the sampler can refine. Rows reuse the same
[verified score brackets](crates/numkit/src/sampling/continuous.rs).
Equal words share a score and complementary words have opposite
scores. Combining their signed factors exactly resolves cancellations
that independent intervals could never settle, including a constant
row at a rounding tie.

For each nonzero combined factor, take the lower score endpoint for
the lower product if the factor is positive, and the upper endpoint
if negative. Reverse those choices for the upper product. Two
`DecimalDot` accumulators add these products and the mean exactly.
If both endpoints round to the same nearest-even result, monotonicity
certifies the row. Otherwise refine the scores used by that row.
An unresolved row returns `Range` for the entire vector. The sampler
stores O(d) extra decimal values.

[Tests](crates/numkit/tests/sampling/multivariate.rs) compare
[correlated reference vectors](crates/numkit/tests/sampling/multivariate.txt)
from independent inverse error function evaluations. They also check
diagonal factors, zero exponents, replay and severe cancellation.

### Continuous distributions

With `stats`, [scalar continuous draws](crates/numkit/src/sampling/continuous.rs)
use the same two consecutive words as `next_u64()`, least significant
word first. For the resulting integer w, `unit_open()` returns the
exact decimal U(w) = (2w + 1) / 2⁶⁵. Under an independent uniform
word model this selects equal-probability midpoints in (0, 1).
The midpoint grid excludes both endpoints and one half.

- `normal(mean, std_dev, precision)` applies the standard normal
  quantile, scales it by a positive standard deviation and adds the
  mean. Complementary words give opposite standard scores. Before
  scaling, the extreme scores are about ±9.15529.
- `exponential(rate, precision)` returns −ln(1−U) / rate for a
  positive rate. The complement is exactly U(!w). The largest
  unrounded variate on the grid is 65 ln(2) / rate.
- [`gamma(shape, scale, precision)`](crates/numkit/src/sampling/continuous/shapes.rs)
  takes a **scale**. The mean of the underlying law is shape × scale.
  With shape one this corresponds to the exponential law with rate 1/scale.
- `beta(a, b, precision)` takes two shapes. Its rounded value may equal
  one even though the exact midpoint probability is strictly below one.

These are discrete approximations. A sequence of two-word draws
revisits the same state after 2⁶³ draws, so a stream cannot visit
every possible 64-bit word pair in this pattern. More significant
digits do not increase the randomness. Each successful scalar draw
consumes exactly two words, including retries at higher working precision.
An error consumes none. Repeating an unchanged call at the same
stream position repeats the error.

Use positive precision. Normal draws require enough workspace for the
Gaussian inverse seed and its directed forward checks. Exponential draws refine directed
logarithm bounds until both quotient bounds round to the same
nearest-even value. A unit rate uses the certified logarithm directly.
Gamma and beta draws accept positive finite shapes and the precision
supported by the corresponding inverse for the supplied inputs. They
use the exact smaller probability U or 1−U with the corresponding
guarded lower or upper inverse. Even valid parameters can exceed
the inverse solver’s work or range limits, giving `Range`. Silently
skipping a failed draw would change the sample.

For a normal draw, the scalar and vector methods round the exact
midpoint-grid transform to nearest, ties to even. With requested
precision p, the affine refinement starts at p + 24 seed digits. On
an inconclusive inverse or affine decision, increase the seed width
d to 2d + 48. Clamp each seed width to `Context::MAX_PRECISION / 2 - 48`.
Each attempt uses 2(d + 48) places for
[directed forward checks](crates/numkit/src/math/certified_exp/gaussian/inverse.rs)
against the exact probability. The seed only chooses probes. The
verified bracket, including the directed √2 scaling, goes directly to
the affine projection. No intermediate rounded score is required.
Exhausting the solver limit gives `Range`. As with other arbitrary
precision operations, use trusted precisions and allow for working
storage.

[Independent tests](crates/numkit/tests/sampling/normal.rs) use
[directed MPFR bounds](tools/sampling_normal.py) to check
cancellation around 24, 80 and 160 places, deeper residuals and two
values straddling the same rounding boundary. See the
[proof scope](proofs/README.md#normal-scores) and run
`cargo bench --locked --features stats --bench sampling` for ordinary
and cancellation cases.

[Tests](crates/numkit/tests/sampling/continuous.rs) compare the
[reference stream](crates/numkit/tests/sampling/continuous.txt)
to independent 200- and 370-digit transforms, including at one
significant digit. [Gamma and beta checks](crates/numkit/tests/sampling/shapes.rs)
compare both inverse tails with [independent bisections](crates/numkit/tests/sampling/shapes.txt)
of the regularized integrals.

### Dirichlet sampling

With `stats`, [`dirichlet(shapes, places)`](crates/numkit/src/sampling/continuous/dirichlet.rs)
samples a **quantized** simplex vector. Supply at least two shapes satisfying
the gamma limits and request a number of fractional places that
leaves room for 24 guard digits in the gamma inverse. At zero places
the entire unit goes to the largest weight. A successful
d-dimensional draw consumes 2d words in coordinate order. An error
leaves the stream at its original position, even if the final
normalization fails.

The ideal distribution normalizes independent positive gamma variables.
This simulation draws unit-scale gamma weights at `places + 24`
significant digits, subject to the same discrete probabilities and
approximate inversions as scalar draws.

The normalization builds one integer total in descending exponent
order. At a sufficiently large gap the remaining weights cannot
receive a grid unit. Their combined positive contribution can still
break a tie, so the total retains a small positive term. The
[comparison proof](crates/numkit/src/sampling/continuous/dirichlet.rs)
bounds that term. The algorithm keeps the floor counts and recomputes
remainders during selection, avoiding a full-width integer for each
component. The largest remainders receive the leftover units. Earlier
components win ties.
Every result has exponent `-places`, and the sum is exactly one.
Each coordinate is within one grid unit of its share of the computed
weights. That bound accounts only for quantization. Even with positive
weights, a coordinate can become zero or one. On a tenths grid, at most
ten coordinates can be positive.

[Tests](crates/numkit/tests/sampling/dirichlet.rs) include
[reference vectors](crates/numkit/tests/sampling/dirichlet.txt)
from independent incomplete integral bisections followed by rational
apportionment.

### Discrete sampling

[`Categorical`](crates/numkit/src/sampling/discrete.rs) samples indices
with replacement. Supply a slice of nonnegative integer weights and
an equally long or longer `u32` scratch buffer. The constructor validates
everything before writing inclusive cumulative weights, one slot
per weight in order. An empty or all-zero distribution is invalid.
A short buffer or a total above `u32::MAX` gives `Range`. Extra slots
are untouched. Construction takes O(n) time and retains only a borrow
of the prefix table.

Each `draw` calls `sample_below(total)` once, even for a single positive
weight. Binary search finds the first cumulative value strictly above
the ticket in O(log n) comparisons. Each category therefore owns exactly
its weight in tickets, including none for a zero weight.

Use `Pcg32::sample_without_replacement(values, count)` to select positions
uniformly in place. The return value splits the slice into the selected
prefix in draw order and the unselected remainder. The order of that
remainder may change. Duplicate values remain distinct by position.

Given n positions and k requested samples, partial Fisher–Yates moves
a uniformly selected remaining element into each successive slot.
Every ordered k-tuple of distinct positions thus has probability
1 / (n · (n−1) · … · (n−k+1)) under the independent uniform word model.
There are k bounded draws and swaps, except that a final singleton
requires neither. No heap allocation is needed. A count above n gives
`Invalid` and lengths above `u32::MAX` give `Range`. On error the stream
and the caller's storage are unchanged.

## Auditing decimal input

Choose a parser according to what a successful read must guarantee.

| Entry point | Fixed point | BID and DPD |
| --- | --- | --- |
| `str::parse` | Exact numerical fit | Nearest even at the word's precision |
| `parse_exact` | Exact numerical fit | Exact numerical fit, including exact subnormals |
| `parse_quantum` | Also preserve exponent and zero sign | Also preserve the quantum |
| `parse_round(text, mode)` | Rounded value or conversion error | Value and `Status`, or a parse error |

```rust
use numkit::{ConversionError, Fixed64, Rounding};

type Cents = Fixed64<2>;
assert_eq!(Cents::parse_exact("12.340")?.raw(), 1234);
assert_eq!(Cents::parse_quantum("12.340"), Err(ConversionError::Inexact));
assert_eq!(Cents::parse_exact("12.345"), Err(ConversionError::Inexact));
assert_eq!(Cents::parse_round("12.345", Rounding::HalfUp)?.raw(), 1235);
# Ok::<(), ConversionError>(())
```

Even strict floating-point parsers accept explicit infinities and NaNs.
Check `is_finite()` when the field excludes them. `Decimal` parses exactly
with `FromStr`. Use `Context::parse` to apply precision and exponent limits.

Use `syntax::check_decimal(text)` to locate a syntax error in an ungrouped
field. The result gives the cause and a zero-based byte offset. For an
incomplete field the offset is its length. The check uses constant space
and accepts the decimal grammar independently of destination limits.
For example, `-1e+` lacks an exponent digit at byte four, while `1e500`
has valid syntax even when it overflows the destination.

### Decimal literals

`dec!(1_250.00 as Fixed64<2>)` checks the digits at compile time. With
`apd`, `dec!(1.00)` infers `Decimal` and preserves the zeros. Untyped
literals need a coefficient that fits in `u128`. Parse longer inputs.
Run `cargo build` to force constant evaluation of invalid literals.

### Digit groups

Use `Grouping::COMMA.display(&value)` for `1,234.56`. Parsing with a
`Grouping` checks separator positions. Ordinary `FromStr` rejects grouping.
Other presets include `PERIOD`, `SPACE`, `APOSTROPHE` and `INDIAN`.
Floating words also have `engineering()` for an exponent divisible by three.
It preserves digits and ignores the formatter's precision.

### Quantum and spacing

The last stored place and the distance to the next value can differ.
For `1.00` in `d64`, `quantum()` gives 0.01, `spacing_up()` gives 10⁻¹⁵
and `spacing_down()` gives 10⁻¹⁶. [`Spacing`](crates/numkit/src/traits/spacing.rs)
counts equal values once, including both zero signs. `Decimal` uses the
default context grid for spacing. [`Inspect`](crates/numkit/src/traits/inspect.rs)
counts all stored digits in `coefficient_digits()` and removes trailing
zeros in `significant_digits()`.

## Conversion

Use `From` to widen any BID or DPD word to either encoding at a larger
width, including 96 and 256 bits. For example, `Dpd128::from(Bid64::ONE)`
preserves the quantum. Widening preserves signed zeros, signaling NaNs
and diagnostic digits. It canonicalizes redundant encodings. For
narrowing, choose the exact or rounded conversion below.

Import `Convert`. `D::try_from_exact(&x)` allows changes in scale,
zero sign and redundant bits when they preserve the value. It rejects
unsupported special values, lost significant digits and oversized NaN
payloads. `D::try_from_rounded(&x, mode)` rounds directly to the destination.
For BID or DPD, `try_from_with_status` distinguishes overflow from an
infinite input. Rounded NaNs retain their signaling kind and the low
diagnostic digits that fit.

```rust
use numkit::{Convert, Dpd64, Fixed64, Rounding, d64, dec};

let length = dec!(2.5 as Dpd64);
let cost: d64 = dec!(1.25 as d64) * length;
assert_eq!(Fixed64::<2>::try_from_rounded(&cost, Rounding::HalfEven)?.raw(), 312);
# Ok::<(), numkit::ConversionError>(())
```

Bounded decimal `TryFrom` conversions to and from primitive integers require
an exact fit. `Decimal::from(0.1_f64)` preserves the binary value. Parse
`"0.1"` for one tenth.

For wire data, `to_bits` preserves the word. `to_bid_bits` and `to_dpd_bits`
canonicalize it. Choose `to_be_bytes` or `to_le_bytes` for transport.
[`Dpd<T>`](crates/numkit/src/dpd/mod.rs) compares raw bits, including redundant declets.
`numeric()` views the bits as a numerical DPD value. `decode()` converts
to canonical BID. The word types are `u32`, `u64`, `Bits96`, `u128` and `Bits256`.

### Converting binary floating-point values

All decimal and rational formats, `DecimalUint` and `QuadraticSurd` provide
`to_f32`, `to_f64`, `from_f32` and `from_f64` as inherent methods. They work
without the `num-traits` feature and convert directly without text.
Fixed-width types support all four methods in constant expressions.

`to_f32()` and `to_f64()` return `Conversion::Exact(x)` or
`Conversion::Inexact(x)`, rounding directly to the requested precision
with ties to even.

```rust
use numkit::{Conversion, Fixed64, Rational32};

let n = Fixed64::<0>::from_raw(16_777_217);
assert_eq!(n.to_f32(), Conversion::Inexact(16_777_216.0));
assert_eq!(n.to_f64(), Conversion::Exact(16_777_217.0));
let tenth = Rational32::new(1, 10)?.to_f64();
assert_eq!(tenth, Conversion::Inexact(0.1));
assert_eq!(tenth.value(), 0.1);
assert!(!tenth.is_exact());
# Ok::<(), numkit::ConversionError>(())
```

For 16-bit binary interchange, choose `HalfFormat::Binary16` (IEEE
binary16) or `HalfFormat::BFloat16`. The 21 signed bounded decimal formats,
`Decimal` and the five rational types support `from_half_bits(bits, format)`,
`to_half_bits(format)` and `to_half_bits_round(format, mode)`. Bounded
decimals also support `from_half_bits_round(bits, format, mode)`.
The bounded conversions work in constant expressions.

```rust
use core::cmp::Ordering;
use numkit::{HalfFormat, Rational32, Rounding};

let layout = HalfFormat::Binary16;
let x = Rational32::new(1, 3)?;
let (bits, direction) = x.to_half_bits_round(layout, Rounding::Ceiling);
assert_eq!((bits, direction), (0x3556, Ordering::Greater));
assert_eq!(bits.to_le_bytes(), [0x56, 0x35]);
# Ok::<(), numkit::ConversionError>(())
```

Load and store the raw `u16` in the byte order of your data source.
Widening to binary32 on input is exact for all finite values, including
bfloat16 subnormals. Output is rounded directly to the chosen layout.
For example, 1.000488281250000000000000000000001 rounds to binary16
0x3c01. A binary64 intermediate would lose the last digit and give
0x3c00 under ties-to-even. Decimal NaNs keep only their sign in formats
that support them. Rationals reject nonfinite input and have one zero.

All 21 bounded decimal formats and `Decimal` also provide
`to_f32_round(mode)` and `to_f64_round(mode)`. The second result compares
the signed binary value with the exact decimal input. It is `None` for
NaNs and `Some(Ordering::Equal)` for signed zeros and infinities.
Overflow may produce a finite value or infinity depending on the mode.

```rust
use core::cmp::Ordering;
use numkit::{Fixed64, Rounding};

let x = Fixed64::<1>::from_raw(-1);
assert_eq!(x.to_f64_round(Rounding::Floor), (-0.1, Some(Ordering::Less)));
assert_eq!(x.to_f64_round(Rounding::Ceiling), ((-0.1f64).next_up(), Some(Ordering::Greater)));
```

All five rational types also provide `to_f32_round(mode)` and
`to_f64_round(mode)`. The returned `Ordering` compares the signed binary
result with the exact fraction. `Equal` means exact. Bounded ratios can
use both methods in constant expressions. Binary32 rounds directly
even when a binary64 intermediate would lose the distance to a midpoint.

```rust
use core::cmp::Ordering;
use numkit::{Rational32, Rounding};

let x = Rational32::new(1, 10)?;
assert_eq!(x.to_f64_round(Rounding::Floor), (0.1f64.next_down(), Ordering::Less));
assert_eq!(x.to_f64_round(Rounding::Ceiling), (0.1, Ordering::Greater));
# Ok::<(), numkit::ConversionError>(())
```

The ten rounding modes use binary significand digits. For an inexact
conversion `ZeroFiveUp` increments the truncated magnitude when its last
bit is zero. This rounds to odd, including the least subnormal for a
smaller nonzero magnitude and the largest finite magnitude on overflow.
Exact zero maps to +0. A negative fraction that rounds to zero gives −0.

`from_f32(x)` and `from_f64(x)` start from the exact binary value.

| Destination | Return type | Behavior |
| --- | --- | --- |
| BID, DPD, `Decimal` | `Conversion<Self>` | Round to nearest with ties to even. `Decimal` preserves every finite input exactly. |
| Fixed-point and runtime-scaled decimals | `Result<Conversion<Self>, ConversionError>` | Round once to fit. Reject nonfinite inputs and overflow. |
| Rationals, `QuadraticSurd`, `DecimalUint` | `Result<Self, ConversionError>` | Require an exact finite value that fits. Both signs of zero become zero. |

```rust
use numkit::{Bid64, Conversion, Fixed64};

type Cents = Fixed64<2>;
assert_eq!(Cents::from_f32(0.25)?, Conversion::Exact(Cents::from_raw(25)));
assert_eq!(Cents::from_f64(0.125)?, Conversion::Inexact(Cents::from_raw(12)));
assert!(!Bid64::from_f64(0.1).is_exact());
# Ok::<(), numkit::ConversionError>(())
```

Signed zeros and infinities are exact when the destination supports them.
NaNs preserve their sign and are inexact. Fixed-point types that lose the
sign of zero report an inexact conversion. `DotNetDecimal::from_f64_digits`
first rounds to the requested number of significant digits, then fits the
result to the .NET scale.

The 21 bounded formats also provide `from_f32_round(x, mode)` and
`from_f64_round(x, mode)` as constant functions. Each applies the chosen
decimal rounding mode once to the exact binary value. The original
methods use `Rounding::HalfEven`.

For a decimal intended to round-trip to the same finite binary value,
use `from_f32_shortest` or `from_f64_shortest` on a bounded format or
`Decimal`. These methods use Rust's shortest scientific formatting at
the original binary width and parse the significand on the stack.
The destination must hold that decimal exactly, including the sign of
zero. Otherwise the conversion returns `Inexact` or `Range`. Nonfinite
inputs return `NonFinite`. This recovers a round-tripping value, which
can differ from the decimal literal that produced the float.

```rust
use numkit::{Conversion, Fixed64, Rounding};

type Cents = Fixed64<2>;
// The binary value is slightly greater than one tenth.
assert_eq!(Cents::from_f64_round(0.1, Rounding::Ceiling)?,
           Conversion::Inexact(Cents::from_raw(11)));
assert_eq!(Cents::from_f64_shortest(0.1)?, Cents::from_raw(10));
# Ok::<(), numkit::ConversionError>(())
```

For generic decimal code, `Convert::to_f32(&x)` and
`Convert::to_f64(&x)` retain the exactness information.
The optional `num-traits` interfaces return `Option` as required by that crate.
Use `ToPrimitive::to_f64(&x)` or `<Bid64 as FromPrimitive>::from_f64(x)`
to call those adapters explicitly.

### IEEE binary128 interchange

Decode a raw `u128` with `Decimal::from_binary128_bits` under `apd`
or `Rational::from_binary128_bits` under `apr`. Every finite
magnitude is exact. Use `to_binary128_bits` for ties to even and
`to_binary128_bits_round` for a chosen rounding mode and the direction
of the signed result. See the [binary128 conversion notes](docs/binary128.md)
for special values, bounds and independent checks.

### Two-component binary64 expansions

`DoubleDouble` stores a finite `f64` and its exact rounding residual.
`two_sum` accepts two components in either order. `two_prod` splits a
product using the integer significands. Both work in constant expressions
and need only `core`. They assume IEEE binary64 arithmetic with gradual
underflow and round-to-nearest, ties-to-even.

```rust
use numkit::DoubleDouble;

let x = DoubleDouble::two_sum(1e20, 1.0)?;
assert_eq!(x.hi(), 1e20);
assert_eq!(x.lo(), 1.0);
let difference = x.try_sub(DoubleDouble::from_f64(1e20)?)?;
assert_eq!(difference.hi(), 1.0);
assert_eq!(difference.lo(), 0.0);
# Ok::<(), numkit::ConversionError>(())
```

The pair represents the mathematical sum of `hi()` and `lo()`.
Adding them as ordinary floats rounds away the residual. Keep the pair
for exact `try_add`, `try_sub` and `try_mul`. These checked operations
return `Inexact` when a third component is necessary. A product with bits
below the least subnormal (2⁻¹⁰⁷⁴) also returns `Inexact`, even if its high
component is normal. Intermediate overflow returns `Range`. Constructors
reject infinities and NaNs with `NonFinite`. These expansion helpers
provide checked operations only.

### Four-component binary64 expansions

[`QuadDouble`](crates/numkit/src/expansion/quad.rs) keeps up to four finite
`f64` components with the same arithmetic assumptions as `DoubleDouble`.
Use `from_components` for overlapping terms, `from_f64` for a singleton,
or `QuadDouble::from(pair)` to widen a `DoubleDouble`. The elements of
`components()` are the successive nearest values of the exact remainder.
`hi()` returns the first one. Narrowing via `DoubleDouble::try_from`
requires zero third and fourth components.

For example, with d = 2⁻¹⁰⁴ the square of (1 + d) requires three
components and the cube requires four. The fourth power gives
`ConversionError::Inexact` because the d⁴ term needs a fifth component.

```rust
use numkit::{ConversionError, DoubleDouble, QuadDouble};

let d = f64::EPSILON * f64::EPSILON;
let x = QuadDouble::from(DoubleDouble::two_sum(1.0, d)?);
let cube = x.try_mul(x)?.try_mul(x)?;
assert_eq!(cube.components(), [1.0, 3.0 * d, 3.0 * d * d, d * d * d]);
assert_eq!(cube.try_mul(x), Err(ConversionError::Inexact));
# Ok::<(), ConversionError>(())
```

Addition and subtraction collect up to eight terms. Multiplication
splits up to 16 products into a 32-element stack buffer. All three
operations use `core` and reject an unrepresented remainder. An
intermediate overflow gives `Range` even if a later term would cancel it.
A component product with bits below 2⁻¹⁰⁷⁴ gives `Inexact`.
[Tests](crates/numkit/tests/expansion.rs) independently check all four
rounded components by subtracting them from exact rationals.

### Variable-length binary64 expansions

With `alloc`, [`FloatExpansion`](crates/numkit/src/expansion/variable.rs)
sums arbitrary-length slices of finite binary64 terms. The result
stores exactly the components it needs, keeping one component for zero.
A singleton and a zero product preserve the sign of zero. An empty
slice or exact cancellation yields positive zero.

A component with leading exponent e leaves a residual at most 2^(e−53)
in magnitude. The next component can be no larger than that power of
two. At the subnormal grid every remaining sum is a multiple of 2⁻¹⁰⁷⁴.
Thus at most 1 + floor((1023 + 1074)/53) = 40 components suffice.
Full blocks of 80 pending terms compact to at most 40, keeping scratch
space fixed even when the input slice is long.

Use `try_add`, `try_sub` and `try_mul` to keep the entire result. The
same intermediate overflow and subnormal product limits apply as for
`QuadDouble`. Convert either shorter representation with
`FloatExpansion::from`. Narrow via `DoubleDouble::try_from(&x)` or
`QuadDouble::try_from(&x)`. Both return `Inexact` if any nonzero
component would be discarded. [Tests](crates/numkit/tests/expansion.rs)
check repeated compaction over 7,839 terms, 39-component cancellation,
and dense and sparse products against exact fractions.

## Operators, rounding and formats

| Type | How to calculate | What happens at a limit |
| --- | --- | --- |
| `Fixed*`, `Numeric` | Operators round to nearest even. `checked_mul` and `checked_div` take a rounding mode. | Operators panic on overflow or a zero divisor. Checked methods return errors. |
| `Scaled*`, `Compact64` | The same operators and checked methods with a preferred result scale | Exact sums preserve the finer scale when possible. Products and quotients can change scale to fit. |
| `DotNetDecimal` | Operators or checked methods, nearest even when needed | The same as `Fixed*`. |
| BID and DPD | Operators use nearest even. `*_round` returns a value and flags. | Infinities and NaNs are valid results. A successful `try_*` can contain either. |
| `Decimal` | Operators or a [context](#arbitrary-precision-and-context) | Exact expansion can require storage for every place between operands. |

Every numeric type implements `+`, `-`, `*`, `/`, their assignments, `Sum`
and `Product` for owned and borrowed values. Signed types also implement
negation. Integer coefficients, decimals and rationals add `%`. For types
without infinities or NaNs, eager arithmetic operators panic where the
checked method returns an error, even in release builds. The operators on
[`numkit::real::Real`](crates/numkit/src/real/mod.rs) build an expression and defer
arithmetic errors until evaluation. A point has one zero. Use
`x.round_with(&cx)?`, `x.round_to::<D>(mode)?`, `x.sign()?` and
`x.compare(&y)?` for direct decisions. [Step through an evaluation](docs/real/README.md#reuse-an-expression)
to inspect an expression at several precisions or pause an open decision.

For two BID or DPD values of the same type, `a.scaled_prod(b)` returns a
significand and a separate decimal exponent. The represented value is
`significand × 10^exponent`. A finite nonzero significand has magnitude
in [1, 10). Signed zeros, infinities and NaNs use exponent zero.

```rust
use numkit::{Bid32, dec};

let max = Bid32::MAX;
assert_eq!(max.scaled_prod(max), (dec!(9.999998 as Bid32), 193));
assert_eq!(max.scaled_prod_diff(max, max, max), (Bid32::ZERO, 0));
```

Use `a.scaled_prod_sum(b, c, d)` for `a × b + c × d` and
`a.scaled_prod_diff(b, c, d)` for `a × b − c × d`. Each rounds once,
after cancellation. The default is nearest with ties to even. The
`_round` variants take a rounding mode and return `((significand, exponent), flags)`.
Finite products can cross either exponent limit without raising overflow
or underflow. Invalid inputs follow the ordinary product and fused
product rules.

A sum can overflow in an intermediate step even if the total fits.
[`ExactSum`](#streaming-accumulation) checks only the total. An empty
fixed-point product panics if the scale cannot represent one. An interval
only needs to enclose one. For example, an empty product of
`Interval<Fixed64<-3>>` returns `[0, 1000]`.

For BID and DPD at the same width, the left operand
selects the result encoding. For mixed fixed scales use `checked_mul_to`
or `checked_div_to` to specify the output scale. `Numeric` retains `P`.
Use `checked_mul_div_to` for a product followed by division with a single
final rounding. `checked_round_to_increment` uses the parity of the step
count for ties to even, for example when rounding to a multiple of 0.05.
For `Scaled*` and `Compact64`, `checked_mul_exact`, `checked_div_exact` and
`rescale_exact` reject rounding.

On these same types, append `_with_status` to `rescale`, `checked_mul`,
`checked_div`, `checked_div_to` or `checked_mul_div_to` to get
`Result<(Self, Status), ConversionError>`. The value, scale and errors
match the original method. The preferred scale starts at the input scale,
adds the factor scale for multiplication and subtracts the divisor scale
for division. The [condition checks](crates/numkit/src/fixed/scaled/conditions.rs)
compare exact terms in fixed storage, even for a full-width product.

A numerical change raises `INEXACT` and `ROUNDED`. Reducing the preferred
scale of an exact nonzero result raises only `ROUNDED`, as when storing
`12.000 / 5` as `2.40`. Keeping or adding digits, computing `1 / 8` as
`0.125`, and changing an exact zero's scale are quiet. Only these two
conditions are reported. No context exponent limits or traps apply.

[`Rounding`](crates/numkit/src/midpoint.rs) offers nearest with ties to even
(`HalfEven`), away from or toward zero (`HalfUp`, `HalfDown`), or toward
positive or negative infinity (`HalfCeiling`, `HalfFloor`). The other modes
round toward or away from zero (`Down`, `Up`), toward positive or negative
infinity (`Ceiling`, `Floor`), or by `ZeroFiveUp`.
[`Status`](crates/numkit/src/status.rs) distinguishes discarding digits (`ROUNDED`)
from changing the value (`INEXACT`). Use `contains` to test all flags in
a mask and `intersects` for any.

### Exact widening

Use [`widening_add`, `widening_sub` or `widening_mul`](crates/numkit/src/fixed/widening.rs)
to keep an exact intermediate. All three work in constant expressions and
require no allocation. Choose `checked_mul_to` when you already know the
destination scale and want to round there.

| Input width | Sum or difference at scale `S` | Product at scale `S + B` |
| --- | --- | --- |
| `Fixed32` | `Fixed64<S>` | `Scaled96` |
| `Fixed64` | `Fixed96<S>` | `Scaled128` |
| `Fixed96` | `Fixed128<S>` | `Scaled256` |
| `Fixed128` | `Fixed256<S>` | `Scaled256` |

Both inputs must have the same width. Addition and subtraction also
require the same scale. Multiplication accepts different scales and
stores their exact sum in an `i32`, from −65,536 through 65,534, even
for zero. The sum or difference of two signed n-bit coefficients fits
n + 1 signed bits, and the product fits 2n signed bits. The largest
signed 128-bit product is 2^254. The
[boundary tests](crates/numkit/tests/fixed_widening.rs) include cancellation
before narrowing and signed minimum products. `Fixed256` has no wider
fixed-width destination here.

### Overflow at a fixed scale

`Fixed*` and `Numeric` also have saturating methods. They round once and
return `MIN` or `MAX` at the output scale if the rounded coefficient does not
fit. For `Numeric` these are the decimal limits rather than those of the
storage.

| Methods | Result |
| --- | --- |
| `saturating_add`, `_sub`, `_neg`, `_abs` | The exact value or a limit |
| `saturating_mul`, `_mul_add`, `_rescale` | The rounded value or a limit. A product can exceed the range before the addend brings it back. |
| `saturating_div` | The same, except that a zero divisor returns `DivisionByZero` |

`Fixed*` adds `wrapping_*` and `overflowing_*` for `add`, `sub`, `neg`, `abs`
and `mul`. They keep the low 32, 64, 96, 128 or 256 bits of the correctly
rounded coefficient in two's complement, and `overflowing_*` also returns
whether the coefficient changed. `Numeric` has neither, since its range is
not a power of two.

`DotNetDecimal` has `saturating_add`, `_sub`, `_mul`, `_mul_add` and `_div`
under the rounding rules of the checked methods. A result first moves to a
coarser scale, down to zero. It becomes `MIN` or `MAX` only if the rounded
integer does not fit either. `Scaled*` and `Compact64` have no saturating
methods. There an exact sum can fail for lack of digits, far below the
largest value at the coarsest scale.

### Saturating expressions

Use [`numkit::Saturating`](crates/numkit/src/fixed/saturating.rs) or
`numkit::fixed::Saturating` for signed `Fixed*`, `Numeric` and
`DotNetDecimal`. The wrapper preserves the size of its value. Import it
under an alias alongside `core::num::Saturating` for integers. Each
operator makes its own saturation decision. For example, with one
decimal place and a 99.9 limit, 50 × 2 saturates before subtracting 1.
Fusing the calculation preserves the exact product until the addition.

```rust
use numkit::{ConversionError, Numeric, Rounding, Saturating as Sat};

type Amount = Numeric<3, 1>;
let amount = Sat("50.0".parse::<Amount>()?);
let twice = Sat("2.0".parse::<Amount>()?);
let rebate = Sat("1.0".parse::<Amount>()?);
assert_eq!((amount * twice - rebate).to_string(), "98.9");
assert_eq!(amount.mul_add(twice, -rebate, Rounding::HalfEven).to_string(), "99.0");
assert_eq!(amount.try_div(Sat(Amount::ZERO)), Err(ConversionError::DivisionByZero));
# Ok::<(), ConversionError>(())
```

`+`, `-`, `*` and their assignments keep the declared scale on `Fixed*`
and `Numeric`. Unary minus and `abs` saturate an asymmetric minimum.
Multiplication and `try_div` use half-even rounding. Use `mul_round`,
`mul_add` or `try_div_round` to choose the direction. Division has no
operator because the result must preserve zero-divisor errors.

On `DotNetDecimal`, addition and subtraction prefer the finer scale,
multiplication prefers the sum of scales and division prefers the
difference, bounded below by zero. Division can use extra places for
fractional results. The scale stays within 0–28, and fitting can round
to a coarser scale before saturation. The sign of zero is reversed by
unary minus. The [wrapper tests](crates/numkit/tests/saturating.rs)
include signed limits, ties, scale changes and signed zeros.

### Recovering the rounding error

For two finite BID or DPD values of the same type, `try_augmented_add`,
`try_augmented_sub` and `try_augmented_mul` return a pair `(hi, lo)`.
The leading term rounds to nearest with ties toward zero. The exact
mathematical sum of the two terms recovers the original result. Adding
them in the same format may round the residual away again.

```rust
use numkit::{Bid32, ConversionError, dec};

let x = dec!(1.000001 as Bid32);
let (hi, lo) = x.try_augmented_mul(x)?;
assert_eq!(hi, dec!(1.000002 as Bid32));
assert_eq!(lo, dec!(1e-12 as Bid32));
# Ok::<(), ConversionError>(())
```

An exact leading term has a positive zero residual. The methods reject
nonfinite inputs with `NonFinite` and overflow of the leading term with
`Range`. A product can require digits below the least subnormal. In this
case the method returns `Inexact`, since two numbers on the same decimal
grid cannot represent the exact product.

### Pairs of products

`a.cmp_products(&b, &c, &d)` compares exact products even when either would
overflow. NaN and zero times infinity are unordered. `try_mul_add_mul` and
`try_mul_sub_mul` round once after addition or cancellation. On floating
words zero times infinity signals invalid before NaN propagation. Otherwise
a signaling NaN has priority. Subtraction preserves the NaN sign.

```rust
use numkit::{ConversionError, Fixed64, Rounding, dec};

let x = dec!(0.05 as Fixed64<2>);
let y = dec!(0.10 as Fixed64<2>);
let mode = Rounding::HalfEven;
assert_eq!(x.checked_mul(y, mode)?.raw(), 0);
assert_eq!(x.checked_mul_add_mul(y, x, y, mode)?.raw(), 1);
# Ok::<(), ConversionError>(())
```

Use `const_mul_add_mul_from` or `const_mul_sub_mul_from` on any BID or
DPD destination to mix four bounded operands. These methods work with
`core` alone and round only the final sum or difference. For example,
each product below exceeds the decimal32 range but their difference fits.

```rust
use numkit::{Bid32, Bid128, Dpd128, Rounding, Status};

let a = "1000000000000000000000000000000001".parse::<Bid128>()?;
let b = "1e64".parse::<Dpd128>()?;
let c = "1e50".parse::<Bid128>()?;
let d = "1e47".parse::<Dpd128>()?;
let (z, flags) = Bid32::const_mul_sub_mul_from(
    a.const_operand(), b.const_operand(), c.const_operand(), d.const_operand(),
    Rounding::HalfEven);
assert_eq!(z, "1e64".parse::<Bid32>()?);
assert!(!flags.contains(Status::OVERFLOW));
# Ok::<(), numkit::ParseError>(())
```

Each exact product fits in 512 bits and has at most 154 decimal digits.
[Wide alignment](crates/numkit/src/fixed/scaled256.rs) retains 157 positions.
If either product loses nonzero digits, its retained part has at most 153
positions against the other term's 157. Cancellation then leaves ample
guard digits even at the largest destination precision of 70. Subtraction
borrows for a discarded fraction before the final rounding.
[Tests](crates/numkit/tests/destination_products.rs) check all ten modes.

### Checked integer division

`checked_div_rem` returns a truncating quotient and remainder. For −10
divided by 6 the pair is (−1, −4). `checked_div_rem_euclid` returns
(−2, 2). `checked_rem_near` uses the nearest quotient with ties to even.
Each pair satisfies `a = q × b + r` exactly. Inputs must be finite and the
divisor nonzero. The integer quotient must fit at scale zero for floating
words and runtime scales, or at the declared scale for `Fixed*` and
`Numeric`. Request only the remainder if the quotient might overflow.

### Mixed-width square roots

Use `const_sqrt_from` on a BID or DPD destination to take a square root
of any bounded source. The [integer root](crates/numkit/src/bounded/root.rs)
keeps a guard digit and the remainder through the final rounding.
The preferred exponent is half the source exponent rounded down.
A signed zero keeps its sign and a negative nonzero input signals
`INVALID_OPERATION`. The operation works with `core` alone.

```rust
use numkit::{Bid64, Dpd128, Rounding, Status};

let x = "1.000000000000001000000000000000251".parse::<Dpd128>()?;
let (z, flags) = Bid64::const_sqrt_from(x.const_operand(), Rounding::HalfEven);
assert_eq!(z, "1.000000000000001".parse::<Bid64>()?);
assert!(flags.contains(Status::INEXACT));
# Ok::<(), numkit::ParseError>(())
```

Rounding this root to decimal128 first would produce a decimal64 tie.
The [tests](crates/numkit/tests/destination_sqrt.rs) cover all ten
rounding modes, both encodings and every destination width.

### Choosing a floating-point destination

Use `const_add_from`, `const_sub_from`, `const_mul_from` and
`const_mul_add_from` on the destination BID or DPD type. Each
`const_operand()` preserves the exact value of any bounded source, so inputs
may differ in width, encoding or scale. The result and flags come from
one rounding in the chosen format.
The methods work with `core` alone, including in constant expressions.

```rust
use numkit::{Bid64, Bid128, Dpd128, Rounding, Status};

let x = "1.0000000000000005".parse::<Bid128>()?;
let y = "1e-40".parse::<Dpd128>()?;
let (sum, flags) = Bid64::const_add_from(
    x.const_operand(), y.const_operand(), Rounding::HalfEven);
assert_eq!(sum, "1.000000000000001".parse::<Bid64>()?);
assert!(flags.contains(Status::INEXACT));
# Ok::<(), numkit::ParseError>(())
```

Rounding to decimal128 first would remove the deciding digit and leave
an exact halfway case for decimal64. Use the fused operation to preserve
cancellation even when the product alone exceeds the destination range.

```rust
use numkit::{Bid32, Bid128, Dpd128, Rounding, Status};

let a = "1e50".parse::<Bid128>()?;
let b = "1e50".parse::<Dpd128>()?;
let c = "-1e100".parse::<Bid128>()?;
let (z, flags) = Bid32::const_mul_add_from(
    a.const_operand(), b.const_operand(), c.const_operand(), Rounding::HalfEven);
assert!(z.is_zero());
assert!(!flags.contains(Status::OVERFLOW));
# Ok::<(), numkit::ParseError>(())
```

The [destination kernels](crates/numkit/src/interchange/destination.rs)
align finite operands with a sticky remainder or form an exact 512-bit
product. For fused multiply-add, [wide alignment](crates/numkit/src/fixed/scaled256.rs)
keeps 157 leading positions for products up to 154 digits. The precision
limit applies to the final sum. Special arithmetic uses the destination's
NaN and infinity rules, retaining the low diagnostic digits. A finite operand paired
with an infinity keeps its original sign and zero classification even
when its magnitude alone would overflow or underflow the destination.
[Tests](crates/numkit/tests/destination.rs) compare all ten modes with
the same-width kernels and, with `apd`, a decimal64 context. Fused tests
compare each destination with exact decimal arithmetic followed by one
rounding, including signs, exponents and flags.

### Mixed-width floating-point division

Use `const_div_from` on any BID or DPD destination with two bounded
operands. It works with `core` alone. A nonzero remainder survives to
the single rounding decision, even at the subnormal boundary. Exact
quotients use the difference of the source exponents as the preferred
exponent. Signed zeros, division by zero, NaNs and infinities follow the
destination's `const_div_round` rules.

```rust
use numkit::{Bid64, Bid128, Dpd128, Rounding, Status};

let x = "2000000000000000999999999999999999".parse::<Bid128>()?;
let y = "1999999999999999999999999999999999".parse::<Dpd128>()?;
let (z, flags) = Bid64::const_div_from(
    x.const_operand(), y.const_operand(), Rounding::HalfEven);
assert_eq!(z, "1.000000000000001".parse::<Bid64>()?);
assert!(flags.contains(Status::INEXACT));
# Ok::<(), numkit::ParseError>(())
```

The quotient here lies just above a decimal64 midpoint. Rounding to
decimal128 first would lose the deciding remainder. The
[division tests](crates/numkit/tests/destination_division.rs) compare
results and flags for every destination and rounding mode.

### Dividing an amount

For `Fixed*` and `Numeric`, `allocate_evenly(count)` iterates over equal
shares to within one unit. `allocate_into(&weights, &mut out)` accepts
unsigned or fixed-point weights. The largest discarded fractions receive
the leftover units, with earlier entries winning ties. With `alloc`,
`allocate` returns a vector. See [split_bill](crates/numkit/examples/split_bill.rs).

## Binary floating point

The [`binary::Float` type](crates/numkit/src/binary/float/mod.rs) requires `apb`. It stores
a sign, an odd `BigUint` significand for nonzero finite values and an
`i64` exponent. Both zeros compare equal. NaNs are unordered and have no
payload. `Float::from_parts` removes trailing zero bits without changing
the value. `precision()` counts the remaining bits.

- `binary::Context::new(p)` accepts 1 through `binary::Context::MAX_PRECISION`
  bits. The default is 53 bits with normal exponents from `-MAX_EXPONENT` through
  `MAX_EXPONENT`. `BINARY32`, `BINARY64` and `BINARY128` also set the
  corresponding IEEE exponent bounds.
- `round`, `add`, `sub`, `mul`, `div`, `rem`, `fma` and `sqrt` round once.
  `HalfEven` is the default. `ZeroFiveUp` increments an inexact magnitude
  when its last retained bit is zero. `SUBNORMAL` tests tininess before
  rounding. Tiny inexact results also raise `UNDERFLOW`. `ROUNDED` and
  `INEXACT` are raised together. Use `check()` for deferred traps. See
  the [MPFR comparisons](docs/math/binary-mpfr.md) for exact subnormals
  and tiny values that round to the smallest normal magnitude.
- `UNLIMITED` returns NaN and signals `INVALID_OPERATION` for a repeating
  binary quotient or irrational square root. Exact results beyond resource
  limits signal `INSUFFICIENT_STORAGE`. Large gaps in exact sums can
  require up to `binary::Context::MAX_PRECISION` bits. A finite precision
  bounds this work.
- `Float::try_from` accepts a borrowed `Decimal` or `Rational` exactly.
  For rounding, use the context's `from_decimal` or `from_rational`.
  `to_ratio`, `to_rational` and `to_decimal_exact` expand powers up to
  `binary::Context::MAX_PRECISION`, subject to available storage.
  `to_f32` and `to_f64` return the nearest value with its `Conversion` status.
- Default display uses exact decimal text for absolute binary exponents
  through 4096 and hexadecimal text such as `0x3p-5000` beyond that.
  Both spellings parse exactly. Use `Context::parse` for inexact decimals.

Use [`nth_root`, `recip_nth_root` and `pow_ratio`](docs/math/binary-roots.md)
for real roots and rational powers rounded directly to a binary context.
The denominator is reduced before testing the sign domain.

[Binary `log_base`](docs/math/binary-log-base.md) identifies rational
answers by exact integer arithmetic and rounds the quotient once.
For example, `cx.log_base(&Float::from(3), &Float::from(9))` returns
one half without raising `INEXACT`.

Binary floats implement `Math` and its constituent traits.
Digits, precision, `quantize` and `scaleb` use base two. Spacing and
neighbor operations on values use the default 53-bit grid.
`binary::Context` supports `checked`, `eval` and `eval_with` for binary
calculations. The decimal context accepts binary inputs through
`Operand` and returns decimal results. If the exact expansion
exceeds the exponent or storage bounds, `try_as_decimal` returns a range
error and `as_decimal` supplies a signaling NaN.

Use [binary `log2p1` and `log10p1`](docs/math/binary-shifted-logs.md)
to round the logarithm of one plus a dyadic input directly. They
preserve signed zeros and detect exact powers before refinement.

Use [binary `exp2m1` and `exp10m1`](docs/math/binary-shifted-exps.md)
to round a power of two or ten minus one in a single step. The methods
preserve signed zeros and handle exact results and midpoints directly.
Use [binary `exp10`](docs/math/binary-shifted-exps.md#direct-power-of-ten)
to round 10^x directly, including tiny values below the normal range.

Use [binary `logaddexp`](docs/math/binary-logaddexp.md) to round
ln(exp(x)+exp(y)) without forming the individual exponentials.
It preserves the direction of a correction too small to represent.

Both contexts implement [`FloatContext`](crates/numkit/src/float_context.rs). This
includes elementary functions, `gamma`, `erf` and `erfc`. Binary elementary functions use directed bounds and refine them until
the rounded value and status agree. Exact identities and one-sided
corrections can settle the result earlier. Some shortcuts still need
independent verification, so a blanket correct-rounding guarantee
remains open. Exhausted working storage or an unresolved series in
`UNLIMITED` raises `INSUFFICIENT_STORAGE` and returns NaN.

For [binary sine and cosine in half-turns](docs/math/binary-tan-pi.md#sine-and-cosine),
use `cx.sin_pi(&x)`, `cx.cos_pi(&x)`, `x.sin_pi()` or `x.cos_pi()`.
Both refine directed bounds after exact reduction. Sine at integers
returns zero with the sign of x. Cosine at half-integers returns
positive zero.

For [binary tangent in half-turns](docs/math/binary-tan-pi.md), use
`cx.tan_pi(&x)` or `x.tan_pi()`. Exact quarter turns and pole signs
match the decimal convention. Other finite results use directed
series bounds and a single final projection.

For [binary normalized sinc](docs/math/binary-sinc.md), use
`cx.sinc_pi(&x)` or `x.sinc_pi()`. It reduces the argument exactly
and refines directed bounds until the rounded value and flags agree.
Both signed zeros give one and nonzero integers give positive zero.

Use [binary `asin_pi`, `acos_pi`, `atan_pi` and `atan2_pi`](docs/math/binary-atan-pi.md)
to round inverse circular functions directly in half-turns. They handle
signed axes, exact diagonals and the rational cases before refinement.

Both contexts evaluate generalized continued fractions with `wallis`
and `lentz` and factored series with `binary_split` and
`binary_split_dynamic`. Use `Term<binary::Float>` and
`Factors<binary::Float>` for binary calculations. Both types default
to `Decimal` when the type parameter is omitted.
### Currency tags and minor units

[`money::Money<C, S>`](crates/finance/src/money.rs) (in `numkit-finance`) pairs a caller-defined
currency tag with `Fixed128<S>` in the core build. A minor unit is
`10^(-S)` major units. The caller chooses the scale and tag, including
whether a negative scale (e.g. whole hundreds at `-2`) is appropriate.
Distinct marker types and scales cannot be added. For runtime tags, both
addition and subtraction check equality before arithmetic, even for zero.
Use exact conversion or pass a rounding mode for fractional minor units.
Equal and weighted shares keep the tag and sum to the original amount.
The module has no currency table, exchange rates or date dependency.

## Arbitrary precision and Context

Enable `apd`. `Decimal` keeps the input's digits. A [`Context`](crates/numkit/src/decimal/context.rs)
selects the precision, exponent bounds, rounding, clamping and trap mask for
each operation. Arithmetic accepts mixed `Operand` inputs and returns
`Decimal`. Each operator inside `eval` or `eval_with` uses that context.

```rust
# #[cfg(feature = "apd")] {
use numkit::{Context, Decimal, Rounding, Status};

let mut cx = Context::new(2)?.with_rounding(Rounding::HalfUp);
let one = Decimal::ONE;
let eight = Decimal::from(8);
let result = cx.eval_with((&one, &eight), |(a, b)| a / b * 2)?;
assert_eq!(result.to_string(), "0.26"); // 0.125 rounds to 0.13 before doubling.
assert!(cx.clear_status().contains(Status::INEXACT));
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

- `+`, `-`, `*`, `%` and generic fused multiply-add use `UNLIMITED` for
  exact arithmetic within resource limits. A repeating division under
  `UNLIMITED` produces NaN and `INVALID_OPERATION`. Use `checked_div_exact`
  for a specific failure reason.
- `/` and generic elementary functions use `DEFAULT` at 16 significant
  digits. Set a finite precision with `Context::new`. `DECIMAL32` through
  `DECIMAL256` apply the corresponding interchange limits and clamping.
- For floating words, `InterchangeContext` gets precision from the type
  and needs no allocator. For all signed `DecimalFixed` types use
  [`fixed_add` and `fixed_sub`](docs/math/fixed-sums.md),
  [`fixed_mul`, `fixed_div`, `fixed_mul_div` and `fixed_rem`](docs/math/fixed-products.md),
  [`fixed_fma`, `fixed_mul_add_mul` and `fixed_mul_sub_mul`](docs/math/fixed-fma.md),
  [`fixed_scaleb`, `fixed_quantize` and `fixed_round_to_int`](docs/math/fixed-rounding.md) or
  [`fixed_sqrt`](docs/math/roots.md#square-roots-with-context-flags).
  These methods record rounding conditions and preserve checked
  errors. Both context types accumulate conditions until
  `clear_status`. `check` inspects all accumulated traps. `checked` and
  `eval` report only conditions from the current block that intersect the
  parent's trap mask, then retain the flags in the parent.

### Plain decimal text with a byte limit

Use [`Decimal::write_plain`](crates/numkit/src/decimal/text/plain.rs)
when a protocol requires exact digits without exponent notation.
Supply the output slice to set a hard byte limit. `plain_len()` gives
the required length in constant time, including the sign and point.
Apply an application limit before using that length to allocate memory.
Writing borrows the coefficient and allocates no temporary storage on
the heap. [Tests](crates/numkit/tests/decimal_plain.rs) cover long
coefficients, exponent limits and short buffers.

A negative exponent retains its fractional places, including zeros.
A positive exponent expands into integer digits and loses the original
quantum when parsed back. For example, `1.20e4` becomes `12000`.
Zero retains its sign, with no point for a nonnegative exponent.
Infinities and NaNs return `NonFinite`. A short slice or a length
outside the platform's slice range returns `Range`. Both errors leave
the output unchanged.

### Context operations

| Task | Methods |
| --- | --- |
| Change policy | `with_exponents`, `with_rounding`, `with_clamp`, `with_traps` |
| Read and classify | `parse`, `from_ratio`, `class`, `is_normal`, `is_subnormal` |
| [Real Airy functions](docs/math/airy.md) | `airy_ai`, `airy_bi` |
| Choose a scale | `round`, `quantize`, `quantize_like`, `rescale`, `reduce`, `round_to_int`, `integral_value` |
| [Real hypergeometric series](docs/math/hypergeometric.md) | `hyp0f1`, `hyp1f1`, `hyp2f1` |
| Compare and step | `compare`, `compare_signal`, `min`, `max`, `min_mag`, `max_mag`, `next_plus`, `next_minus`, `next_toward` |
| [Complete elliptic integrals](docs/math/elliptic-integrals.md) | `elliptic_k`, `elliptic_e`, `elliptic_pi` |
| Work with digits | `logb`, `scaleb`, `shift`, `rotate`, `and`, `or`, `xor`, `invert` |
| [Integer-order Bessel functions](docs/math/bessel.md) | `bessel_j`, `bessel_i` |
| [Second-kind Bessel functions](docs/math/bessel-second.md) | `bessel_y`, `bessel_k` |
| [Integer-order Hankel functions](docs/math/hankel.md) | `hankel_1`, `hankel_2` |
| Evaluate series | `wallis`, `lentz`, `binary_split`, `binary_split_dynamic` |
| Discount payments (`numkit-finance`) | [`npv`](docs/math/cash-flows.md) for equal periods, [`xnpv`](docs/math/dated-flows.md) for dates |
| [Real Riemann zeta](docs/math/riemann-zeta.md) | `zeta` |

Enable `special` for Airy, Bessel, Hankel, elliptic, hypergeometric and
zeta functions. For payment methods, enable `apd` on `numkit-finance`
and import `numkit_finance::ContextFinance`.

Most context arithmetic methods use the corresponding trait name without
`try_`. Use `fma` for fused multiply-add and `log_base` for an arbitrary
base. `sqrt` always rounds half-even, as the General Decimal Arithmetic
specification requires. `sqrt_round` takes a direction. `cbrt`, `nth_root`,
`hypot` and `hypot3` use the context's direction.

### Limits on decimal input

Exact parsing with `s.parse::<Decimal>()` checks the **stored** exponent
after subtracting the fractional digit count. Its magnitude must fit
`MAX_EXPONENT + Context::MAX_PRECISION`. For example, an exponent one
above this bound is valid with a significand of `1.0`, since the
fractional zero reduces the stored exponent by one.

`Context::parse` accepts exponent strings of any length and applies
the context's rounding and exponent rules. A valid literal can overflow
or underflow. [These tests](crates/numkit/tests/decimal_parse_exact.rs)
exercise both paths. Check the length of untrusted text before parsing.

### Working storage

`Context::new(p)` sets the number of significant digits in a rounded
result. It accepts `1..=Context::MAX_PRECISION`. The default adjusted
exponent range is ±`MAX_EXPONENT` (±999,999,999,999,999,999). These
[context bounds](crates/numkit/src/decimal/context.rs) leave room for
signed exponent arithmetic and intermediate sizes on the target.

| Type | What must fit |
| --- | --- |
| `Decimal` | A context can request up to `Context::MAX_PRECISION` decimal digits. Exact expansion can require storage for the entire coefficient. |
| [`BigFixed<S>`](docs/math/big-fixed.md) | The coefficient **after** scaling to exponent −S must fit `Context::MAX_PRECISION` digits and available storage. Checked conversion reports `ConversionError::Range` on overflow. |
| [`binary::Float`](#binary-floating-point) | `binary::Context::MAX_PRECISION` counts bits. Exact shifts and conversions also need space for the expanded value. |

For example, `9e10000000` has one significant digit as a `Decimal`.
At scale zero it needs 10,000,001 digits. The
[BigFixed tests](crates/numkit/tests/big_fixed.rs) exercise that conversion.
The older module constant `numkit::MAX_PRECISION` is still exported.
Use the associated constants above to check precision.

```rust
# #[cfg(feature = "apd")] {
use numkit::{BigFixed, Context, Decimal};

let x: Decimal = "9e4".parse()?;
assert_eq!(x.precision(), 1);
let cents = BigFixed::<2>::try_from(&x)?;
assert_eq!(cents.as_decimal().precision(), 7); // 90000.00
assert_eq!(Context::new(10_000_001)?.precision(), 10_000_001);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Precision alone does not bound memory or running time. Exact addition of
`1e9999999` and `1` needs ten million digits. Rounded addition can skip
most of the gap. Conversely, a rounded function can need extra guard
digits, argument reduction or repeated refinement. Check input length,
exponents and requested precision before processing untrusted data.
An allocator can accept a reservation on an overcommitting system even
when physical memory is insufficient.

`Context::UNLIMITED` requests exact arithmetic. Some operations cannot
satisfy that request even with ample memory. For example, π has no finite
decimal expansion. A quiet NaN alone does not identify the cause. Check
the status or trap the relevant condition.

```rust
# #[cfg(feature = "apd")] {
use numkit::{Context, Status};
let mut cx = Context::UNLIMITED.with_traps(Status::INSUFFICIENT_STORAGE);
assert_eq!(cx.checked(|c| c.pi()), Err(Status::INSUFFICIENT_STORAGE));
assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
# }
```

With `numkit-finance` and its `apd` feature, the
[rates](docs/math/rates.md), [cash flow](docs/math/cash-flows.md),
[dated cash flow](docs/math/dated-flows.md) and bond calculations size
their work from the inputs and context. Solver iteration counts still
control when a search stops. The certified Gaussian functions
refine until the result and flags are decided or the working storage
is exhausted. Some
[special functions](docs/math/trig-integrals.md) still impose fixed
argument or precision limits. Check the operation's
[numerical guarantees](docs/math/guarantees.md) before relying on a
rounding decision.

Use `add_into`, `sub_into`, `mul_into`, `div_into`, `rem_into`, `fma_into`
or `round_into` with a mutable `Decimal` to reuse its coefficient allocation.
An inline result releases that allocation. Large products and divisions
can allocate temporary storage on each call. To reuse those buffers, pass
a mutable `Scratch` to `mul_into_with_scratch`, `fma_into_with_scratch`,
`div_into_with_scratch` or `rem_into_with_scratch`. The context records
the flags and the destination owns the result. Both can outlive the
scratch buffers.

```rust
# #[cfg(feature = "apd")] {
use numkit::{Context, Decimal, Scratch};

let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
let y = Decimal::from_decimal_limbs(false, &[456; 512], 0).unwrap();
let mut ctx = Context::UNLIMITED;
let mut out = Decimal::ZERO;
let mut scratch = Scratch::new();
ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
ctx.fma_into_with_scratch(&mut out, &x, &y, &Decimal::ONE, &mut scratch);
# }
```

The first product grows the result and scratch buffers. The second
operation reuses both. At precisions up to 37 digits, `mul_into_with_scratch`
keeps large products in scratch so rounding to an inline result leaves the
buffer available for the next call. This works with both global and custom
allocators. Larger inputs can grow either buffer. Conversions, fallback
arithmetic and numeric values can still allocate separately.
See [destination measurements](tools/destination/README.md).

### Allocators for values and reusable storage

With Rust 1.100 or later, enable the feature for the type you need
and pass an allocator to an `_in` constructor. For example, replace `Scratch::new()` above with
`Scratch::new_in(&arena)` when `arena` implements `core::alloc::Allocator`.
A shared reference satisfies the clone requirement without copying the
arena. The ordinary constructors use the global allocator and remain
available on Rust 1.94.

| Constructor | Storage using the allocator |
| --- | --- |
| `Decimal::new_in`, `zero_in`, `one_in`, `parse_in`, `from_decimal_limbs_in`, `from_parts_in`, `compose_in` | Coefficient or NaN payload above the inline range |
| `DecimalUint::new_in`, `from_limbs_le_in` | Promoted unsigned integer limbs |
| `Decimal::decompose_in` | Coefficient bytes in `Parts` |
| `BigFixed::<S>::from_i128_in`, `from_raw_in`, `parse_exact_in` | Fixed-scale decimal coefficient |
| `FloatExpansion::from_f64_in`, `from_components_in` | Normalized binary64 components |
| `RationalPolynomial::new_in` | Descending coefficient vector |
| `Scratch::new_in` | Scaled operands and recursive arithmetic scratch |
| `ExactSum::<Bid128>::new_in`, `ExactDot::<Bid128>::new_in` and other BID/DPD 96, 128 and 256 formats | Bins that outgrow inline storage |
| `BarycentricTable::new_in`, `PchipTable::new_in` | Sorted point references and weights, or slopes |
| `CubicSpline::natural_in`, `clamped_in`, `akima_in` | Slopes and construction buffers |
| `GaussLegendre::new_in`, `with_iteration_limit_in` | Nodes, weights and mapped samples |
| `reverse::Tape::new_in` | Recorded nodes and temporary adjoints |
| `RationalPolynomial::real_root_counter_in` | Retained Sturm chains and their coefficient lists |

A decimal retains the allocator when its coefficient fits inline. On
promotion, arithmetic operators use the left operand's allocator. Assignment,
`clone_from` and `Context` methods ending in `_into` keep the destination's
allocator. Use `clone_in` to copy a decimal or unsigned coefficient to another
allocator. `into_coefficient` and `from_coefficient` move the limb buffer.

```rust,ignore
use numkit::{Context, Decimal, Scratch};
use std::alloc::System;

let values = System;
let temps = System;
let x = Decimal::parse_in("123456789012345678901234567890", &values).unwrap();
let y = Decimal::new_in(123456789012345, 2, &values);
let mut out = Decimal::zero_in(&values);
let mut scratch = Scratch::new_in(&temps);
let mut ctx = Context::UNLIMITED;
ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
assert_eq!(out, &x * &y);
```

Shared references to allocators implement `DecimalAllocator` automatically.
An owned, cloneable local allocator can opt into decimal arithmetic with
`impl numkit::DecimalAllocator for MyAllocator {}`. The ordinary constants,
`FromStr`, and context methods returning `Decimal` use global storage.
For APIs that require an ordinary `Decimal`, use `x.clone_in(std::alloc::Global)`.

Decimal addition, subtraction, multiplication, fused multiply-add,
division, remainder and rounding use the same arithmetic for global,
custom and mixed allocators. The returning and destination methods
borrow operand digits and round in place. Without an explicit `Scratch`,
destination methods use the destination allocator for temporary buffers.
Arithmetic operators use the left operand's allocator. Assignments can
reuse its coefficient even when the right operand uses a different allocator.

When these operations return an ordinary `Decimal`, the first custom
operand supplies temporary storage and a promoted final result uses the
global allocator. `DecimalUint` multiplication and division use the left
allocator. `decompose_in` writes the coefficient bytes directly into the
requested allocator.

Other operations, including binary float conversions and integer square
roots, can still use global buffers. `DecimalSum` and `DecimalDot` keep
their sparse bins in a globally allocated `BTreeMap`. Tape identities
and nested big integers keep their own allocation policies.

## IEEE minimum and maximum

All BID and DPD words provide `minimum`, `maximum`, `minimum_number` and
`maximum_number`. Their magnitude forms (`minimum_magnitude` through
`maximum_magnitude_number`) compare absolute values first and break ties
by signed value. The methods order −0 below +0. Equal values of the same
sign follow the decimal total order, preserving the selected quantum.

| Operation | One quiet NaN | One signaling NaN |
| --- | --- | --- |
| IEEE minimum and maximum | NaN | NaN |
| IEEE Number variants | Number | Number |
| GDA min and max | Number | NaN |

Every signaling NaN raises `INVALID_OPERATION`, even when a number wins.
Two NaNs always produce a quiet NaN. Propagated NaNs retain the sign and
payload of the first signaling NaN, or the first quiet NaN if neither
signals. A selected subnormal raises `SUBNORMAL` without underflow.
For flags, use the word's `_with_status` method or the corresponding
`InterchangeContext` operation. See the [extrema tests](crates/numkit/tests/extrema.rs).

## General Decimal Arithmetic

[General Decimal Arithmetic 1.70](https://speleotrove.com/decimal/decarith.html)
defines operations, rounding and conditions for floating-point decimals.
`Context` implements the operation set. Fixed point has its own range and
error rules. [Conformance results](VERIFICATION.md#gda) distinguish the
extended and simplified dialects.

| Operation | BID and DPD differences |
| --- | --- |
| Power | [`pow_round` and `InterchangeContext::pow`](docs/power.md) check rounding bounds and return GDA conditions. `try_pow` reports none. |
| Square root, exp, ln, log10 | Select `HalfEven` for GDA rounding. |
| ln and log10 of zero | Floating words raise `DIVISION_BY_ZERO`. GDA raises no condition. |
| Nearest remainder and scale by power of ten | Use `InterchangeContext::rem_near` and `scaleb_like` for GDA limits. |

Traps are deferred. Conversion syntax, impossible division and undefined
division also set `INVALID_OPERATION`. Invalid settings return
`InvalidContext` at construction. `INVALID_CONTEXT` remains available for
reporting a GDA condition. Insufficient storage has its own condition. The `DECIMAL*` presets trap all conditions except
`ROUNDED`, `INEXACT` and `SUBNORMAL`. `BASIC` also leaves `LOST_DIGITS`
untrapped. Use `with_traps(Status::EMPTY)` for extended defaults.
For GDA-compatible exponent bounds keep Emin within one of −Emax and Emax
above five times the precision. `with_exponents` also accepts asymmetric
limits. `parse_simplified` and `simplified` select the older arithmetic
rules, including operand rounding before subtraction.

## Exact Halton points

[`Halton::new(dimensions, start)`](crates/numkit/src/rational/halton.rs)
starts an unscrambled sequence in the unit cube. A point at index i
uses the first `dimensions` prime bases, taking the first 64 from a
built-in table and generating higher primes dynamically up to `u64` prime
bases. Reverse the digits of i in each base across the radix point. For
example, index 5 starts with 5/8, 7/9 and 1/25. Index 0 gives the origin.
Start at 1 for points in the open cube. The last index is `u64::MAX`,
after which the stream stays exhausted.

Use `take` to bound a run. The full sequence has 2⁶⁴ points, so its
length can exceed `usize`. The iterator skips directly to `nth` and
`last`. Use `point_at(i)` for absolute access without changing the
cursor. The returned `HaltonPoint` iterates lazily in either direction,
yielding exact `Rational128` values. For any `u64` prime base, the
numerator fits in `i128` and the denominator fits in `u128`. Each
coordinate costs at most 64 digit steps (with dynamic prime stepping
past 64 dimensions), and neither iterator allocates. Both are available
in the core build.

The [tests](crates/numkit/tests/halton.rs) recover each coordinate's
digits and check one point per cell in a grid with 8 × 9 × 5 bins.
These stratification properties do not give independent random samples
or an error estimate. Short prefixes in the higher coordinates can be
strongly correlated.

## Rational arithmetic

[`Rational32` through `Rational256`](crates/numkit/src/rational/mod.rs) use a signed
numerator and an unsigned denominator of the named width. Checked
arithmetic reduces before checking the final range. Zero becomes 0/1,
so converting a decimal loses its scale and any negative zero sign.

`widen()` doubles the component width in one exact step, including in
constant expressions. The sequence is `Rational32` → `Rational64` →
`Rational128` → `Rational256`. For a specific larger destination use
`From`, or chain `widen()` in a constant expression. Use `TryFrom` for
checked narrowing.

Enable `apr` for arbitrary-precision [`Rational`](crates/numkit/src/rational/big.rs).
Both magnitudes stay inline through 256 bits. Larger values use heap storage.
Operators are exact on all five types. On the bounded ones they panic if
a reduced component does not fit.

`Default` is zero on all five types. With `num-traits` they also implement
`Num`, `Signed`, `Inv`, `Pow<i32>`, the checked operations, `ToPrimitive`
and `FromPrimitive`. The bounded widths add `Bounded`, from the least to the
greatest numerator over one. The infallible traits panic on overflow or a
zero divisor just as the operators do. For example, `1/4294967295` has no
`Rational32` inverse. Use the checked traits for fallible arithmetic.
Even on `Rational`, `Pow<i32>` panics if the allocator refuses the space for
the power. Use `checked_powi` to handle that error.
`Rational` implements `MulAdd`, and each operand can be owned or borrowed.
The bounded types offer `checked_mul_add` for explicit range checks.

With `apr`, bounded rational types retry oversized components and long
decimals at arbitrary precision before narrowing the reduced ratio. Without
`apr`, components must fit 512 bits before reduction and decimal expansion
uses at most 154 digits.

Use `Rational::new` for machine integers, `Rational::from_ratio` for a `BigInt`
numerator and a `BigUint` denominator, or `Rational::from` to widen a
fixed-width rational. For example, adding 2⁻⁵¹² to one needs 513 bits
for each component.

```rust
# #[cfg(feature = "apr")] {
use numkit::{BigUint, Rational};

let step = Rational::from_ratio(1.into(), BigUint::from(1u8) << 512usize)?;
let sum = Rational::ONE + &step;
assert_eq!(sum.numerator().bits(), 513);
assert_eq!(sum.denominator().bits(), 513);
assert_eq!(sum - Rational::ONE, step);
# }
# Ok::<(), numkit::ConversionError>(())
```

For a fixed-width decimal destination, choose how to round a fraction
that falls between two representable values.

```rust
use numkit::{Fixed64, Rational64, Rational256, Rounding, Status};

type Cents = Fixed64<2>;
let fraction = Rational256::from(Rational64::new(1, 3)?);
assert!(Cents::from_rational_exact(fraction).is_err());
let (share, flags) = Cents::from_rational_round(fraction, Rounding::Ceiling)?;
assert_eq!(share.raw(), 34);
assert!(flags.contains(Status::INEXACT));
# Ok::<(), numkit::ConversionError>(())
```

- `to_rational` on a bounded decimal shares the expansion limits of
  `to_ratio`. Use `from_big_rational_exact` or `from_big_rational_round`
  for a `Rational` input. `Rational::to_decimal_scale` rounds once to a
  signed scale. `decimal_places` reports the nonrepeating length and
  whether the expansion terminates.
- `RationalContext` sets separate bit budgets for the numerator magnitude
  and denominator. `limit_denominator` minimizes absolute error under a
  cap. `simplest_between` finds the smallest denominator in a closed range.
- Decimal `continued_fraction` and `convergents` expose successive terms
  and fractions. The nearest choice under a cap can lie between convergents.
  For π rounded to 16 digits, a cap of 100 gives 311/99. Equal errors
  favor the smaller denominator, then the smaller numerator. The signed
  iterator can reject `Rational256` denominators above the signed maximum.
  For user-supplied series set an iteration limit on `Context::wallis`
  or `Context::lentz`.
- [`DayCount::year_fraction`](docs/math/day-counts.md) (in `numkit-finance`) gives the time between
  two `CivilDate` values as an exact `Rational64`.

### Bounded sums of fractions and products

Use [`BoundedRationalSum`](crates/numkit/src/rational/fused/sum.rs) to
mix terms and products from any of the four bounded rational widths.
The default state holds up to 511 numerator magnitude bits and 512
denominator bits, enough for any one product. Each update or partition
merge uses fixed 1,024-bit cross products, reduces the whole result
and then checks both stored limits. `with_limits` sets smaller budgets.
A failed update preserves the previous sum. Partitions and ordering can
affect whether intermediate results fit. Every successful sum is exact.

`value()` requires the reduced sum to fit `Rational256`. For direct
rounding use `from_rational_sum_round` on a bounded decimal destination.
It keeps 78 significant digits and a remainder flag until the final
rounding. The [tests](crates/numkit/tests/bounded_rational_sum.rs)
include a perturbation of 2⁻⁴⁸⁰ on each side of a cent midpoint, failed
merges, cancellation and reuse.

### Repeating decimals and width changes

On `Rational32` through `Rational256`, use
[`write_repeating_decimal`](crates/numkit/src/rational/decimal/repeating.rs)
to write exact text into a byte slice without allocation. A short
buffer returns `Range` and stays unchanged. Its length bounds work
and counts every byte, including the sign, point and parentheses.
`decimal_places` gives the number of fractional digits before the
period and a flag for termination. The writer can emit more than the 154
digits that `parse_decimal` reads without `apr`.
The [long-period tests](crates/numkit/tests/bounded_repeating.rs) include
a 200-digit prefix followed by a 982-digit period.

```rust
use numkit::Rational64;

let x = Rational64::new(-1, 28)?;
let mut out = [0; 13];
assert_eq!(x.write_repeating_decimal(&mut out)?, "-0.03(571428)");
# Ok::<(), numkit::ConversionError>(())
```

With `apr`, `Rational::parse_decimal` accepts decimal exponents and
repeating blocks. Limit `decimal_digits()` with `take` for
nonterminating expansions. Ordinary `FromStr` accepts integers and fractions.

```rust
# #[cfg(feature = "apr")] {
use numkit::Rational;

let sixth = Rational::parse_decimal("0.1(6)")?;
assert_eq!(sixth, Rational::new(1, 6)?);
assert_eq!(sixth.to_repeating_decimal(3)?, "0.1(6)");
# }
# Ok::<(), numkit::ConversionError>(())
```

Widen with `From` and narrow with `TryFrom`. Both components of the
reduced value must fit. `Rational::numerator_limbs` and `denominator_limbs`
expose unsigned base-2⁶⁴ words, least significant first. Read the sign
separately or consume the value with `into_parts`.

## Closed intervals

[`Interval<T>`](crates/numkit/src/interval.rs) includes both finite, ordered endpoints.
`singleton` starts from a stored value. `enclose` converts outward. For
bounded operands, arithmetic rounds the lower endpoint down and the upper
endpoint up. A divisor containing zero returns `DivisionByZero`, including
when zero is an endpoint. Square root requires a nonnegative interval.

```rust
use numkit::{Fixed64, Interval, Rounding};

type Cents = Fixed64<2>;
let x = Interval::new(Cents::from_raw(-100), Cents::from_raw(200))?;
let square = x.try_square()?;
assert_eq!(square.bounds(), (Cents::ZERO, Cents::from_raw(400)));
assert_eq!(square.try_round_to::<Cents>(Rounding::HalfEven)?, None);
# Ok::<(), numkit::ConversionError>(())
```

`try_square` accounts for the same input occurring twice. Multiplying
independent copies could give a negative lower bound. `try_magnitude`
and `try_mignitude` return the largest and smallest absolute values.

- On all bounded formats, `Interval::try_pown(n)` and `Ball::try_powi(n)`
  enclose integer powers by repeated outward products. Intermediate
  rounding can widen these bounds. BID and DPD intervals also have
  `try_powi(n)` for directed endpoint evaluation. The zeroth power
  encloses one even at zero. Negative powers by repeated products
  take the reciprocal first. Even powers preserve the minimum at zero.
  On [−2, 3] the third power gives [−8, 27] and the fourth gives [0, 81]
  when all bounds fit exactly.
- For BID and DPD inputs, `try_pow` takes an independent exponent
  enclosure and requires a strictly positive base enclosure. The result
  encloses exp(exponent × ln(base)). Each stage rounds outwards and can
  widen the result. For `Decimal`, use `powi_with`, `pow_with` and
  `Interval::recip_with` with a finite-precision context.
- For BID and DPD words, `Interval` and `Ball` provide `try_exp` and
  `try_ln`. Logarithms require a strictly positive input enclosure.
  Unresolved rounding and overflow return `ConversionError::Range`,
  including when an input ball's endpoints exceed the finite range.
  Symmetric output balls can extend below zero near exponential underflow.
- BID and DPD balls also provide `try_exp2`, `try_exp_m1`, `try_log2`,
  `try_log10` and `try_ln_1p`. Base-two and base-ten logarithms require a
  positive lower endpoint. For `try_ln_1p` the lower endpoint must exceed
  −1. The [ball tests](crates/numkit/tests/ball_functions.rs) check coverage
  of both directed bounds after rounding the center.
- BID and DPD intervals and balls also support `try_sin`, `try_cos`,
  `try_tan`, `try_asin`, `try_acos`, `try_atan`, `try_atan2` and the
  six hyperbolic and inverse hyperbolic functions. [Ball methods](crates/numkit/src/ball/functions.rs)
  enclose the [interval image](docs/interval-trig.md) before recentering.
  A tangent pole in the outward input interval gives `Invalid`. For a
  split result from a decimal or binary measurement, use [RealSet](docs/real/README.md#measured-sets).
- With `apd`, `Interval<Decimal>` and `Ball<Decimal>` provide
  [`sin_cos_with`, `sin_with`, `cos_with` and `tan_with`](docs/interval-trig.md#decimal-intervals-and-balls)
  and [inverse trigonometric methods](docs/interval-inverse.md#decimal-arctangent).
  These use a finite-precision context with room for working guard digits
  and argument reduction. Finite tangent inputs must exclude poles.
- `Interval` over BID and DPD words also provides `try_exp2`, `try_exp10`, `try_exp_m1`,
  `try_log2`, `try_log10`, `try_ln_1p` and `try_powi`. Each bound is a directed
  word kernel, [checked against MPFR](crates/numkit/tests/interval_functions.rs).
  Fixed-point endpoints lack these since their kernels round an approximation.
- `try_recip`, `try_cbrt`, `try_floor`, `try_ceil`, `try_trunc` and
  `try_round_to_int` work on all 21 bounded formats. `min` and `max` give the
  range of the lesser or greater of two independent values.
- `is_subset`, `is_interior`, `is_disjoint`, `is_less`, `is_strictly_less`,
  `precedes` and `strictly_precedes` compare whole intervals.
- [`overlap`](crates/numkit/src/interval/overlap.rs) classifies the relative
  position of two intervals. For example, [1, 3] meets [3, 5], while
  the singleton [3, 3] starts [3, 5]. Exchange the operands with
  `Overlap::reverse`. Endpoint quantum and zero signs have no effect.
- `try_cancel_sub` and `try_cancel_add` recover an operand of a sum or
  difference. They return `Invalid` if the second interval is wider.
- `FromStr` reads the `[lower, upper]` form that `Display` writes and rounds
  outward. `Decimal` endpoints stay exact.
- `try_round_to::<D>` answers whether every value rounds to a single
  signed result. Disagreement gives `Ok(None)` and overflow gives an error.
  Destinations are BID, DPD, `Fixed*` or `Numeric`. Agreement alone
  cannot establish the flags for an unknown input.
- `try_midpoint` rounds the exact mean once. `try_radius` covers the farther
  endpoint and can overflow. `try_bisect` shares the midpoint between two
  closed children and returns `None` when no interior midpoint is available.
- With `apd`, use `Interval<Decimal>` and the `*_with` methods to apply a
  context's precision and exponent limits. Flags accumulate and the caller's
  rounding mode survives. With `apr` as well,
  `from_rational` encloses a fraction directly.
- [`Ball<T>`](crates/numkit/src/ball.rs) stores a center and nonnegative radius. Converting
  interval results back to a ball can widen them. Use `try_interval` and
  `try_from_interval`, or `interval_with` and `from_interval_with` for `Decimal`.
- For [direct decimal ball arithmetic](docs/ball-arithmetic.md), use
  `add_direct`, `sub_direct`, `mul_direct`, `fma_direct`, `square_direct`,
  `div_direct`, `recip_direct` and `sqrt_direct`. The radius covers input
  uncertainty and center rounding. These methods require `apd`.
- Operators on both types round outward. They panic on overflow and when the
  divisor contains zero. For `Decimal`, sums and products are exact and
  quotients use `Context::DEFAULT`.
- With `apd`, [`CompactBall`](crates/numkit/src/ball/compact.rs) keeps
  a decimal center and an upward radius of up to 18 significant digits.
  Its direct sums, differences, products and FMA apply the caller's
  context and flags to the center only. [Direct quotients and reciprocals](docs/ball-arithmetic.md#compact-division)
  follow this rule for narrow divisors. Broad divisors use full decimal
  bounds and their context flags before the radius is compacted.
  [Compact squares and square roots](docs/ball-arithmetic.md#compact-squares-and-square-roots)
  use full bounds near zero or with insufficient division clearance.
  If the exact image starts at zero, its enclosure also starts at zero.

### Complex enclosures

[`Complex<Ball<T>>`](docs/complex-boxes.md) represents a closed Cartesian
box for `Decimal` with `apd` or `binary::Float` with `apb`. Use `contains` for a complex point, `contains_box`
for another box and `conj` for reflection. The context methods `add_with`,
`sub_with`, `mul_with` and `div_with` enclose independent operands.
A divisor containing the origin gives `DivisionByZero`. The methods
`abs_with` and `norm_sqr_with` return nonnegative real balls.

## Extended intervals

`ExtendedInterval<T>` supports the 21 bounded endpoint formats and, with
`apd`, arbitrary-precision `Decimal`. For either representation, pass
`None` for a missing endpoint. Use `empty()` for the empty set and
`entire()` for all real numbers. A reversed pair or nonfinite endpoint
produces an ill-formed interval. The original `Interval<T>` API still
rejects these inputs.

All bounded endpoints support `try_cbrt`. BID and DPD also support
[exponentials, logarithms, inverse trigonometric and hyperbolic functions](docs/extended-elementary.md).
A partial domain weakens the decoration to `Trv`. For example, the natural
logarithm of [0, 1] gives the ray (−∞, 0].

For [real powers](crates/numkit/src/extended/real_power.rs), pass an
independent exponent interval to `try_pow` on BID or DPD and `pow_with`
on `Decimal`. The domain is x > 0 for every y, together with x = 0 for
y > 0. Negative bases are outside this domain even at integer exponents.
Discarding a pair of inputs gives `Trv`. For example, [0, 1] raised to
[−1, 1] gives [0, +∞) with `Trv`. Restricting the exponent to [1, 2]
gives [0, 1] with `Com` for common inputs.

Select the extrema by comparing the base bounds to one and the exponent
bounds to zero. Finite BID and DPD bounds use the directed
[`powr` kernel](docs/power.md#ieee-754-powr) with the existing scalar
error estimates. Decimal bounds use the identity, reciprocal, square
or square root for exponents 1, −1, 2 or 0.5. Other nontrivial cases
use certified logarithms and exponentials with directed multiplication.
Intermediate results can widen the enclosure and must fit the context.
[Tests](crates/numkit/tests/extended_real_power.rs) cover exact grids,
partial domains, unbounded limits and fractional powers from Arb.

`try_neg`, `try_add`, `try_sub`, `try_mul`, `try_mul_add` and `try_square`
take all valid sets. Zero times an unbounded set is `{0}`. Finite endpoint
overflow returns an error. An endpoint that does not affect a bound
cannot cause one.

For [integer powers](crates/numkit/src/extended/pown.rs), call `try_pown(n)`
on any bounded format or `powi_with(n, cx)` on `Decimal`. Every nonempty
valid input to the zeroth power encloses one, even {0}. Negative exponents
exclude zero and give the hull of the remaining image. Excluding zero
gives `Trv`. For example, [−2, 1] to the power −2 gives [0.25, +∞),
while the power −3 gives the entire line. The power −2 of {0} is empty.

Even powers depend on the nearest and farthest points from zero. Select
these before taking any reciprocal so the gap between opposite rays is
preserved until the final hull. Intermediates use directed rounding at
each reciprocal and product. They must fit and can widen the result.
The [power tests](crates/numkit/tests/extended_pown.rs) check signs,
limits and decorations against an exact grid and compare finite values
with rational powers.

`try_div_split` excludes zero from the divisor and returns up to two
closed components in increasing order. `try_div` gives their hull and
`try_recip` that of the reciprocals. `try_sqrt` uses the nonnegative
part of the input. Use `hull` and `intersection` for set operations.

For all endpoint types, [pointwise extrema](docs/extended-elementary.md#pointwise-extrema)
`min` and `max` return exact ranges with the weaker decoration. To enclose
powers of ten on finite or extended intervals, use `try_exp10` for BID
and DPD or [`exp10_with`](docs/extended-elementary.md#decimal-powers-of-ten)
for `Decimal`.

With [decimal endpoints](crates/numkit/src/extended/decimal.rs), use
`as_bounds()` to borrow the optional endpoints or `into_bounds()` to
take ownership. Construction, membership, set relations, hull,
intersection and decoration handling work without a context.
`add_with`, `sub_with`, `mul_with`, `square_with`, `sqrt_with`, `ln_with` and
`exp_with` take a mutable `Context`. Use `square_with` for the same
variable on both sides of the product. Finite results round outward and
contribute status flags. An unbounded side needs no finite endpoint calculation.
For example, the exponential of all real numbers gives [0, +∞) with
`Dac`. Applying the logarithm to that result gives all real numbers
with `Trv` because the logarithm excludes zero. The `try_*` arithmetic
methods here require bounded endpoint formats.
[Tests](crates/numkit/tests/extended_decimal.rs) compare set operations
with fixed-point intervals and directed arithmetic with finite decimal
intervals in every rounding mode.

Use [`mul_add_with`](crates/numkit/tests/extended_decimal_fma.rs) for
x·y + z with a single outward rounding per finite bound. The product
may exceed the context's exponent range before cancellation. For
example, at three digits with maximum exponent 2, 999 × 2 − 1997
gives [1, 1].

For a decimal divisor, [`div_split_with`](crates/numkit/src/extended/quotient.rs)
excludes zero, rounds the quotient components outward and joins components
that touch or overlap. A zero-only divisor gives the empty set. Use
`div_with` for the hull and `recip_with` for the hull of reciprocals.
For example, dividing [1, 2] by [−3, 2] at three digits gives two rays
(−∞, −0.333] and [0.5, +∞), each with `Trv`. The hull is the entire line.
Only the split form needs to represent the two inner bounds.
[Exact corner tests](crates/numkit/tests/extended_decimal_products.rs)
check products and quotients at three precisions.

For [reverse multiplication](docs/interval-reverse.md),
`b.try_mul_rev_to_pair(c)` encloses the possible missing factors x
in b·x = c. If b and c both contain zero every x works. Use
`try_mul_rev` for the hull or `try_mul_rev_in` to restrict x to a
candidate interval before taking the hull.

With decimal endpoints, use [`tan_split_with`](docs/interval-trig.md#decimal-tangent-and-unbounded-arcs)
to retain both rays of a tangent image crossing one pole when they are
disjoint, or `tan_with` for their hull.
[`exp_rev_with` and `ln_rev_with`](docs/interval-exp-ln-reverse.md)
enclose preimages under the exponential and logarithm. Use
[`cosh_rev_to_pair_with`](docs/interval-cosh-reverse.md) to retain
both branches of the hyperbolic cosine preimage.

The relations of `Interval` extend to empty and unbounded sets using
the IEEE 1788 rules. They ignore decorations and return false for an
ill-formed operand. `subset`, `interior`, `disjoint` and `less` are aliases
for `is_subset`, `is_interior`, `is_disjoint` and `is_less`. The `precedes`
predicate compares all pairs of points, while `less` compares
corresponding endpoints.

`ExtendedInterval::overlap` returns `None` for NaI in either position.
For valid inputs it returns one of the 16 IEEE 1788 overlap states.
`BothEmpty`, `FirstEmpty` and `SecondEmpty` distinguish empty operands.
Two rays unbounded on the same side share the corresponding bound.
[The overlap tests](crates/numkit/tests/interval_overlap.rs) exercise
all states and both operand orders on bounded formats and `Decimal`.

`try_cancel_sub` and `try_cancel_add` return all real numbers if there
is no solution.

[`try_round_to_int`](crates/numkit/src/extended/rounding.rs) takes the hull
of the pointwise results in any rounding mode. An image containing several
integers has at most `Def`. A constant image touching a rounding jump has
at most `Dac`. For `ZeroFiveUp` any integral endpoint counts as a possible
jump. The [tests](crates/numkit/tests/decorated_round.rs) compare finite
bounds with `Interval` and check unbounded rays and ties.

`nai()` and `ill()` construct the same invalid datum. `is_nai()` excludes
the empty interval. Use `weaken` to lower a guarantee. Requesting `Ill`
discards the bounds and returns NaI.

The tests cover [arithmetic](crates/numkit/tests/extended_arithmetic.rs),
[division and roots](crates/numkit/tests/extended_interval.rs) and
[relations](crates/numkit/tests/interval_relations.rs). Decorations are
`Com` for bounded continuous evaluation, `Dac` for continuous evaluation
that can involve unbounded sets, `Def` for defined but possibly
discontinuous evaluation, `Trv` for empty sets or partial domains,
and `Ill` for ill-formed input. Operations propagate the weakest guarantee.
This includes `hull` and `intersection`, where IEEE 1788 always assigns `Trv`.
These operations do not establish full IEEE 1788 conformance.

## Linear convolution

For a [full linear convolution](docs/math/convolution.md) use
`Complex::try_convolve_with_scratch` with two nonempty complex
sequences. It writes n + m − 1 output samples after all transforms
succeed. With `alloc`, `Complex::try_convolve` reserves the workspace.

## Discrete Fourier transforms

For a row-major grid use [`Complex::try_fftn_with_scratch`](crates/numkit/src/fft/axes.rs)
or `Complex::try_fftn` with `alloc`. The [multidimensional FFT guide](docs/math/fftn.md)
describes axis order, inverse scaling, scratch sizes and rounding.

Use [`Complex::try_fft`](crates/numkit/src/fft.rs) on a mutable slice of
BID or DPD complex samples. Supply a positive power of two that fits
exactly in the component format. No extra sample buffer is allocated.
The input and output are in natural order.

`FftDirection::Forward` uses exp(−2πijk/N) without scaling, so bin zero
is the sum of the inputs. `Inverse` uses the opposite sign and divides
each butterfly by two for an overall 1/N normalization. Fused pairs of
half-products avoid losing a small component before a sum. Each rotation
and butterfly rounds in the component format. A round trip can lose digits.

Invalid lengths and nonfinite inputs leave the slice unchanged. An
arithmetic failure during the transform can leave partially transformed
data. The [tests](crates/numkit/tests/fft.rs) compare all ten formats
against a [direct Acb sum](tools/fft.py).

For real input and output, [cosine and sine transforms](docs/math/cosine_sine.md)
provide type II and its normalized type-III inverse. Both use a single
complex FFT plus a real permutation and rotations.

For any positive length, use
[`Complex::try_fft_with_scratch`](crates/numkit/src/fft/bluestein.rs)
with a buffer of `Complex::fft_scratch_len(N)?` complex elements, or let
`Complex::try_fft_any` allocate that buffer with the `alloc` feature.
Both delegate powers of two to the in-place method above with zero scratch
and the same partial-mutation behavior. The scratch API works in core-only
builds, ignores the buffer's previous contents and leaves any excess
elements untouched.

For other lengths Bluestein's algorithm uses a cyclic convolution of
length M, the smallest power of two at least 2N − 1. The two buffers take
2M complex elements in total. M must fit the scalar exactly, and the
combined buffer must fit the platform's allocation size limit. Overflow,
insufficient scratch or failed reservation gives `ConversionError::Range`.
Input validation and workspace checks precede mutation. A later arithmetic
failure can change the scratch prefix but leaves these samples unchanged.

The convolution uses three radix-two transforms for O(N log N) work. The
quadratic phase indices are reduced modulo 2N before scalar conversion.
The inverse divides the result by N after the convolution. Large finite
inputs can overflow during convolution even if every output would fit.
Roundoff accumulates in the rotations, products and transforms, with
potentially large relative errors near cancellation. The
[arbitrary-length tests](crates/numkit/tests/bluestein.rs) check both
directions against independent direct sums, including prime and composite
lengths.

### Real signals

For N positive real samples,
[`Complex::try_rfft_with_scratch`](crates/numkit/src/fft/real.rs)
stores exactly floor(N/2) + 1 bins in natural order with no scaling.
`Complex::try_irfft_with_scratch` takes that spectrum and an N-sample
output slice. The output length distinguishes odd and even signals with
the same number of bins. The inverse supplies the missing bins by
conjugate symmetry, divides by N and discards imaginary roundoff.

The forward transform sets the imaginary part of DC and the even-length
Nyquist bin to positive zero. The inverse accepts either sign of zero
there and rejects a nonzero imaginary part. For odd lengths greater than
one the final bin can be complex. The [reference
tests](crates/numkit/tests/real_fft.rs) include such inputs and compare
both directions with independent high-precision sums.

Both methods run a full complex FFT despite the compact spectrum.
`Complex::real_fft_scratch_len(N)?` counts N complex elements plus
`Complex::fft_scratch_len(N)?`. Only this prefix of scratch is used.
With `alloc`, `Complex::try_rfft` and `Complex::try_irfft` reserve that
workspace internally. Every method leaves the destination unchanged on
error, including intermediate overflow.

## Composite types

With `apr`, [`Quaternion`](crates/numkit/src/quaternion.rs) stores four
exact `Rational` components in real, i, j, k order. The Hamilton product
is associative and order matters. For example, `I * J = K` and `J * I = −K`.
Iterator products preserve factor order. For nonzero `q`, `checked_recip`
returns `q.conj()` scaled by the reciprocal of `q.norm_sqr()`. Multiplying
by this inverse on the left or right solves different equations. Zero
returns `DivisionByZero`. Large components and repeated products can
exhaust memory. The [tests](crates/numkit/tests/quaternion.rs) compare
products against exact complex matrices and check two-sided inverses.

[`Octonion`](crates/numkit/src/octonion.rs) stores `a + bℓ` as two
rational quaternions with `apr`. It uses the Cayley–Dickson product
`(a,b)(c,d) = (ac − conj(d)b, da + b conj(c))`. Parenthesize products
explicitly. For example, `(I * J) * L = KL` and `I * (J * L) = −KL`.
Only addition has an iterator reduction. The squared norm is the sum
of both quaternion squared norms. Every nonzero value has a two-sided
inverse and `checked_recip` returns `DivisionByZero` for zero.
The [tests](crates/numkit/tests/octonion.rs) check the oriented Fano
triples, alternativity, Moufang identities and cancellation.

With `apd`, [`Complex<Decimal>`](crates/numkit/src/pairs/decimal.rs)
accepts a mutable `Context` as the final argument to `add_with`,
`sub_with`, `mul_with`, `div_with`, `norm_sqr_with` and `abs_with`. Each
component rounds once in the requested mode. Multiplication fuses the two
products per component. Division forms the exact conjugate products and
squared magnitude before dividing. The magnitude takes a directed square
root of the exact sum of squares. The [tests](crates/numkit/tests/complex_decimal.rs)
cover both exponent limits and all ten rounding modes.

Both components contribute flags even if one overflows. Overflow returns
`Range`, including finite saturation. Nonfinite inputs and zero divisors
are rejected before flags change. In `Context::UNLIMITED`, repeating
quotients and irrational magnitudes return `Invalid`. An exact sum that
the allocator cannot store returns `Range` and raises
`INSUFFICIENT_STORAGE`. Zero products do not extend a nonzero term with
trailing zeros.

[Complex Decimal elementary functions](docs/math/complex-decimal.md)
include `arg_with`, `exp_with`, `ln_with`, `sqrt_with`, `sin_with`, `cos_with`,
`tan_with`, `sinh_with`, `cosh_with` and `tanh_with`. A signed imaginary
zero selects the side of the negative real axis. Composite
formulas round in stages, starting with 24 extra working digits.
The circular and hyperbolic sine, cosine and tangent can use up to
128 additional digits for small arguments. The final rounding uses
the caller's mode.

For decimal floats, `Dual` provides `try_tan`, `try_asin`, `try_acos` and
`try_atan` in radians. At ±1 the inverse sine derivative divides the seed by
positive zero. The inverse cosine derivative has the opposite sign. A zero
seed gives NaN at either endpoint. See the [derivative tests](crates/numkit/tests/dual_trig.rs).

For decimal floats [`Dual::try_pow` and `Dual::try_powi`](crates/numkit/src/pairs/power.rs)
keep the scalar power as the value. At a positive base the derivative of
`x^y` is `x^y (y x′ / x + y′ ln x)`. For a negative base the derivative
requires an integer exponent with zero seed. A varying exponent gives
a NaN derivative even when the value is real. At zero, positive powers
use the right derivative for the base and a zero contribution from the
exponent. A zero base seed keeps that branch constant. Nonpositive powers
of zero and nonfinite inputs have a NaN derivative.

The derivative rounds in stages. The integer power retains the full
`i32` exponent, though its multiplier may round at scalar precision. The
calculation can drop a derivative term far below working precision. For
an overflowing or underflowing value, smaller powers can recover a
[finite derivative](crates/numkit/tests/dual_powers.rs). With `apr`,
`Dual<Rational>::checked_powi` gives an exact rational derivative and
follows the rational convention that the zeroth power is one.

[`Dual` exponentials and logarithms](crates/numkit/src/pairs/power.rs)
include `try_exp2`, `try_exp10`, `try_log2`, `try_log10` and `try_log`.
For `v = log_b(x)` both arguments may vary. The derivative is
`(x′ / x − v b′ / b) / ln(b)`. It requires finite inputs, positive
values and a base other than one. Otherwise the derivative is NaN.
[Separating exponents](crates/numkit/tests/dual_bases.rs) lets the
seed ratios cancel even if each alone would overflow. Derivatives
round in stages and can lose relative accuracy near cancellation.

[`Dual` hyperbolic functions](crates/numkit/src/pairs/hyperbolic.rs) include
`try_sinh`, `try_cosh`, `try_tanh`, `try_asinh`, `try_acosh` and `try_atanh`.
At one for acosh and ±1 for atanh, the derivative divides the seed by
positive zero. Outside the real domain both components are NaN. The
tanh derivative divides by cosh twice, so it can remain nonzero after
tanh rounds to ±1. If sinh or cosh overflows at a finite argument, a
[small seed](crates/numkit/tests/dual_hyperbolic.rs) can still give a
finite derivative. In that case the calculation splits exp(|x|)/2 into
factors and drops the negligible relative correction exp(−2|x|).

Derivatives round in stages. In `1 ± t²` a term far below working precision
can be dropped. When the square dominates, tangent and inverse tangent
apply its factors separately to avoid overflow. These decisions use the
format precision or the default context precision for `Decimal`.

`Jet::variable(a)` seeds the expansion at `a`. Multiplication truncates at
degree N. `try_div` requires a nonzero denominator at the expansion point.
For composition, expand the outer function at the value of the inner
function and pass the inner increment with constant term zero to
`try_compose`. Decimal scalars with the corresponding elementary operations
also support `try_exp` and `try_sin_cos`. Use `Rational` for exact polynomial
coefficients. A jet alone provides no bound on the discarded remainder.

| Need | Type and behavior |
| --- | --- |
| A scalar gradient with shared intermediates | [`reverse::Tape<T>`](crates/numkit/src/reverse.rs) records up to a caller-specified number of nodes under `alloc`. Use `gradient` for repeated reverse sweeps and `reset` to invalidate existing handles. |
| A numerical key | [`Finite<T>`](crates/numkit/src/ordered.rs) rejects nonfinite floats and equates both zero signs. |
| An order including NaNs | `Total<T>` follows `total_cmp`. Redundant bits do not affect equality. Both wrappers return the original input via `into_inner`. |
| A value and first derivative | [`Dual<T>`](crates/numkit/src/pairs.rs) differentiates the underlying function before rounding. Seed the input with `variable`. |
| Hessian entries | [`HyperDual<T>`](crates/numkit/src/pairs/hyperdual.rs) carries two first derivatives and their mixed derivative. Seed both directions on one input for its second derivative. |
| Gradients and Jacobians | [`DualN<T, N>`](crates/numkit/src/pairs/gradient.rs) carries `N` first derivatives in an inline array. Seed the inputs with `variables` and read each output's `gradient` as a Jacobian row. |
| Real and imaginary parts | `Complex<T>` uses principal branches for square root and logarithm. Both pair types support decimal floats and, with `apr`, `Rational`. Use `checked_div` for rational components. |
| Higher derivatives | [`Jet<T, N>`](crates/numkit/src/jet.rs) stores the first N Taylor coefficients in ascending order. Use `derivative(k)` to recover the derivative of order k. |
| A single exact radical | [`QuadraticSurd`](crates/numkit/src/surd.rs) represents `a + b√d` with rational inputs and nonnegative `d`. Independent radicals can produce `Inexact`. Use `enclose` for bounds. Requires `apr`. |
| Two independent real radicals | [`Biquadratic`](crates/numkit/src/surd/biquadratic.rs) handles a field of degree four, including √2 + √3. Use `minimal_polynomial` and `isolates` for an exact root certificate. The rational components have no fixed bit limit. Limit sizes for untrusted inputs. Requires `apr`. |
| A lazy expression with an absolute width target | [`real::Real`](docs/real/README.md) refines to the requested width with `enclose`. Use `Accuracy::absolute` to check existing bounds or `Evaluator::step_with_budget` to advance a pass in slices. Requires `real`. |

For BID, DPD and allocating `Decimal` components, `Complex` provides
`try_tan`, `try_sinh`, `try_cosh` and `try_tanh`. The tangents scale the
denominator near poles and use the scalar tangent on the corresponding
axis. A finite angle and an infinite hyperbolic argument give a signed
zero and a signed unit. Off the axes, a nonfinite angle gives two NaNs.
On the real axis, `sinh` and `cosh` keep a signed imaginary zero even
when the real result overflows.

The [principal inverses](crates/numkit/src/pairs/complex_inverse.rs)
`try_asin`, `try_acos`, `try_atan`, `try_asinh`, `try_acosh` and `try_atanh`
take finite components. Signed zeros select the side of a branch cut.
The imaginary part of acosh lies in [−π, π]. The [inverse tests](crates/numkit/tests/complex_inverse.rs)
include both sides of the cuts and high-precision reference values.
The operations round in stages and do not guarantee correct rounding.

If a finite argument overflows scalar `sinh` or `cosh`, the complex
functions split `exp(|x|)/2` into factors and omit the exponentially
small relative correction. This can preserve a finite component.

[Polar forms and powers](crates/numkit/src/pairs/complex_power.rs)
use finite Cartesian inputs and angles in radians. Use `try_to_polar` and
`try_from_polar` with a nonnegative radius. `try_powi` uses repeated
squaring. `try_powf` and `try_powc` follow the principal logarithm, with
signed zeros selecting the side of the negative real axis. Only positive
real powers of zero are supported. The [power tests](crates/numkit/tests/complex_power.rs)
cover both sides, integer extrema and the default decimal working precision.

The [complex tests](crates/numkit/tests/complex_trig.rs) allow for
rounding at intermediate steps. Correct rounding is not guaranteed.

With `arbitrary` or `proptest`, [composite generators](crates/numkit/src/integrations/composite.rs)
draw two scalar inputs. `Complex` and `Dual` retain both components,
including NaNs and infinities. Enclosures replace nonfinite inputs with
zero. `Interval` sorts its endpoints without changing equal-value quanta.
`Ball` takes the magnitude of the second input as its radius, using zero
if that magnitude is unrepresentable. Shrinking repeats these checks.

For a twice continuously differentiable scalar function,
`HyperDual::hessian` evaluates the upper triangle in N(N + 1)/2 calls
and mirrors it. To compute a single entry, use
`HyperDual::variables(values, i, j)` and read `mixed` from the result.
For arbitrary directions u and v, set the two first derivatives of each
input to the corresponding entries of u and v. With a zero mixed seed
the output gives uᵀHv. The [tests](crates/numkit/tests/hyperdual.rs)
compare repeated directions with jets and mixed partials with analytic
Hessians. Intermediate operations can round and overflow. Check
`is_finite` on decimal results and use `checked_div` on rational inputs.

`DualN::new` accepts arbitrary seed rows. For an input seed matrix `S`,
the output rows form `J S`, where `J` is the Jacobian. `N = 0` stores
only the value. Each arithmetic operation uses linear work in `N` and
the scalar arithmetic can round in stages. The [gradient tests](crates/numkit/tests/gradient.rs)
compare each column with a separate `Dual` pass.

For BID, DPD and allocating `Decimal` scalars, `DualN` supports `exp`,
`ln`, `sqrt`, circular trigonometry and its inverses through `try_*`.
Singular derivatives can be infinite or NaN. `checked_add`, `checked_sub`,
`checked_mul` and `checked_div` require finite inputs and results, including
every derivative. With `apr`, `DualN<Rational, N>` has exact arithmetic.
Use `checked_div` to reject a zero denominator without panicking.

## Shared arithmetic

The crate root and `numkit::prelude` export the same shared traits for
fixed-point, decimal and binary arithmetic.

Use the defining trait for a concrete method call. A generic function
can require one trait, several bounds, or [`Math`](crates/numkit/src/traits/number.rs)
for the common groups. Arithmetic on `T` normally returns `T` and
`try_*` reports `ConversionError`. Check floating-point results for special
values separately.

```rust
use numkit::{ConversionError, Fixed64, d64, dec};

fn distance<T: numkit::Roots>(dx: &T, dy: &T) -> Result<T, ConversionError> {
    dx.try_hypot(dy)
}

type Units = Fixed64<0>;
assert_eq!(distance(&Units::from_raw(3), &Units::from_raw(4))?.raw(), 5);
assert_eq!(distance(&dec!(3 as d64), &dec!(4 as d64))?, dec!(5 as d64));
# Ok::<(), ConversionError>(())
```

| Trait | Methods |
|---|---|
| `Convert` | `try_from_exact` and `try_from_rounded` from any `Operand` |
| `Classify` | `is_sign_negative`, `is_finite`, `is_infinite`, `is_nan`, `is_signaling`, `is_zero`, `is_integer`, `exponent`, `precision`, `adjusted`, `same_quantum`, `total_cmp`, `total_cmp_abs` |
| `Inspect` | `digits`, `coefficient_digits`, `integer_digits`, `fractional_digits`, `significant_digits`, `trailing_zeros`, `digit_at`, `is_power_of_ten`, `is_even`, `is_odd`, `fits_precision_scale` |
| `Decompose` | `try_split`, `try_fract`, `try_reduce`, `try_significand`, `try_to_ratio` |
| `Spacing` | `try_quantum`, `try_ulp`, `try_spacing_up`, `try_spacing_down`, `try_ulp_distance`, `try_next_up_by`, `try_next_down_by`, `try_next_up_by_wide`, `try_next_down_by_wide` |
| `Arithmetic` | `try_abs`, `try_neg`, `try_copy_sign`, `try_add`, `try_sub`, `try_mul`, `try_div`, `try_rem`, `try_mul_add` |
| `Round` | `try_quantize`, `try_scaleb`, `try_round_to_int`, `try_floor`, `try_ceil`, `try_trunc` |
| `DivRem` | `try_div_rem`, `try_div_int`, `try_div_floor`, `try_div_ceil`, `try_div_euclid`, `try_rem_euclid`, `try_div_rem_euclid`, `try_rem_near`, `try_is_multiple_of` |
| `Fused` | `cmp_products`, `try_mul_add_mul`, `try_mul_sub_mul` and both arithmetic methods with a `_round` suffix |
| `Fraction` | `try_continued_fraction`, `try_convergents`, `try_limit_denominator` |
| `PolynomialEval` | `try_polyval`, `try_polyval_with_derivative` and both methods with a `_round` suffix |
| `Quantile` | `try_median` and `try_quantile`, with `_round` and `_exact` variants |
| `QuantileMethods` | `try_quantile_with`, with `_round` and `_exact` variants |
| `WeightedQuantile` | `try_weighted_quantile`, with `_round` and `_exact` variants |
| `Mean` | `try_mean`, `try_mean_round`, `try_mean_exact` |
| `Moments` | `try_variance`, `try_std_dev` and `try_covariance`, with `_round` and `_exact` variants |
| `WeightedMean` | `try_weighted_mean`, `try_weighted_mean_round`, `try_weighted_mean_exact` |
| `PolynomialRoot` | `try_polyroot` |
| `Integrate` | `try_integrate`, `try_integrate_round`, `try_integrate_exact` |
| `Interpolate` | `try_interpolate`, `try_interpolate_round`, `try_interpolate_exact` |
| `Special` | `try_erf`, `try_erfc`, `try_gamma` |
| `Norm` | `try_norm_l1`, `try_norm_l2`, `try_norm_inf`, `try_sum_squares`, `try_mean_square`, `try_rms`, each with `_round` and `_exact` variants |
| `Roots` | `try_sqrt`, `try_cbrt`, `try_hypot`, `try_hypot3` |
| `Exp` | `try_e`, `try_pow`, `try_powi`, `try_exp`, `try_exp2`, `try_exp_m1`, `try_ln`, `try_ln_1p`, `try_log2`, `try_log10`, `try_log` |
| `Trig` | `try_pi`, `try_sin`, `try_cos`, `try_sin_cos`, `try_tan`, `try_asin`, `try_acos`, `try_atan`, `try_atan2` in radians. `try_sin_pi` and `try_cos_pi` in half-turns |
| `Hyperbolic` | `try_sinh`, `try_cosh`, `try_tanh`, `try_asinh`, `try_acosh`, `try_atanh` |

[Format-specific bounds](crates/numkit/src/traits/capabilities.rs) add capabilities.
`Neighbors` provides `next_up`, `next_down`, and `next_toward`.
`DecimalEncoding` exposes `Bits` and `Bytes`. `DecimalInterchange` adds
format limits and operations with flags.
`DecimalFixed` exposes a signed scale and explicitly rounded arithmetic.

## Finite slice reductions

For a slice, `T::mean(&xs)` uses ties to even. `mean_round` takes a mode
and reports the final flags. `mean_exact` rejects loss of precision.
The [same convention](crates/numkit/src/reduction/mod.rs) applies to weighted means,
norms, sums of squares, RMS and centered statistics.

Means require a nonempty sample. All entries must be finite, including
those paired with zero weights. Supply equally long slices for a weighted
mean. Weights may be negative, but zero total weight gives `DivisionByZero`.
Empty norms and sums of squares give zero.

Bounded reductions scan occupied windows of 32 base-10¹⁸ bins, sometimes
rereading the input to keep storage independent of the exponent span.
For widely separated exponents, the arithmetic mean can finish from the
leading window when bounds on the lower terms agree on all digits needed
for rounding. Otherwise it processes inputs ordered by exponent in either
direction in one more pass. Unordered inputs can take one pass per occupied
window when cancellation or rounding leaves the bounds inconclusive.
Rounded `Decimal` means and norms retain sparse terms across exponent gaps.
Dense exact alignment asks the allocator for the span of the remaining bins
after cancellation.

### Median and quantiles

[`T::quantile(&mut xs, p, q)`](crates/numkit/src/reduction/quantile.rs)
uses Hyndman–Fan type 7. In a sample of length n, the zero-based rank is
(n − 1) × p/q. For rank i + r/q, interpolate between the observations at
i and i + 1 with weights q − r and r. At an integral rank select just
that observation. `T::median(&mut xs)` uses 1/2. For 1, 2, 3, 4 the median
is 2.5 and the first quartile is 1.75 before rounding.

Use `T::quantile_with(&mut xs, p, q, method)` to choose another convention.
The same argument order applies to `Context` and `InterchangeContext`.
`quantile_with_round` takes the rounding mode last and returns final flags.
`quantile_with_exact` rejects an inexact answer.

For probability P = p/q, the following table uses **one-based** ranks
in ascending order. Clip each rank to the range 1 through n. Types 4–9
interpolate linearly between adjacent observations.

| `QuantileMethod` | Rank or selection rule |
| --- | --- |
| `Type1` | Round nP upward to an integer |
| `Type2` | As type 1, averaging observations nP and nP + 1 when nP is integral |
| `Type3` | Round nP to the nearest integer, choosing the even rank on a tie |
| `Type4` | nP |
| `Type5` | nP + 1/2 |
| `Type6` | (n + 1)P |
| `Type7` (default) | 1 + (n − 1)P |
| `Type8` | nP + (P + 1)/3 |
| `Type9` | nP + P/4 + 3/8 |

Pass two `u64` values with p ≤ q and q > 0. An invalid fraction or empty
sample gives `Invalid`. A NaN or infinity anywhere gives `NonFinite`.
Validation precedes mutation. Selection partitions the slice in place
using `total_cmp`, which orders signed zeros and equal values with
different exponents. Input order may change even if arithmetic fails.

Selection takes linear time. Bounded formats need no heap allocation.
The rank calculation divides n × p by q before applying offsets, keeping
all terms within `u128` even at `u64::MAX`. The interpolation weights sum to
at most 8q. Divide the exact weighted sum before the only rounding.
Bounded formats preserve a single selected observation and raise no
flags for it. For `Decimal`, the context also applies
to a single selected value. Interpolation uses the weighted mean's sparse
numerator.

### Quantiles of frequency counts

Use [`T::weighted_quantile(&mut rows, p, q, method)`](crates/numkit/src/reduction/quantile/weighted.rs)
for a slice of `(value, u64)` pairs. A count of k means k copies of the
value. The sample size n in the table above is the sum of the counts.
For example, `[(30, 1), (10, 1)]` represents 10, 30. At 1/4,
type 1 returns 10 and type 7 returns 15. Doubling the counts makes
the sample 10, 10, 30, 30. Its type 7 first quartile is now 10.

The probability and rounding rules are the same as for plain samples.
`weighted_quantile_round` takes the mode last. `weighted_quantile_exact`
requires an exact fit. Both contexts expose `weighted_quantile`.

All values must be finite, including those with zero counts. Zero counts
then contribute no ranks. An empty or all-zero sample gives `Invalid`.
A total above `u64::MAX` gives `Range`. These checks precede mutation.

Selection may reorder pairs. It partitions at the median **row** and
uses the counts to choose which half contains the requested rank. Each
step visits at most half as many rows as the preceding step. Selection
is linear in the number of rows, even for highly unequal counts. It
never expands the sample. Only actual row indices need to fit `usize`.

## Streaming FIR and IIR filters

[`Fir`](crates/numkit/src/reduction/fir.rs) takes finite taps and a
borrowed history buffer. It uses exact products and rounds each
output once, without allocating, for all 21 bounded decimal formats.
The [filter guide](docs/math/fir.md) describes startup, reset,
rounding flags, recovery from errors and replay costs.
[`Iir`](crates/numkit/src/reduction/fir.rs) adds normalized direct-form I
feedback with a separate output history. It rejects overflow before
committing either history, including directed IEEE overflow.

## Streaming accumulation

Use `ExactSum::push` for finite terms or `ExactDot::add_product` for finite
pairs. `merge` combines partial results before rounding. `mean_round`
divides the sum by its count before rounding. `ExactDot::finish_round::<OUT>`
selects a destination scale for fixed-scale products.

For BID and DPD inputs, `finish_to::<D>(mode)` rounds the exact sum or
dot product directly to any of the ten interchange formats. It returns
the destination value and flags and leaves the accumulator available
for another rounding. This works on `ExactSum`, `ExactDot`, `BorrowedSum`
and `BorrowedDot`. Any destination is available in core builds, including
decimal256. The choice of input storage still follows the table below.

For example, 1.0000000000000005 + 10⁻³⁰⁰⁰ is just above a decimal64
midpoint. With BID128 inputs, `finish_to::<Dpd64>(Rounding::HalfEven)`
gives 1.000000000000001. Rounding first to BID128 would lose the
deciding digit. After cancellation, the accumulator retains six leading
base-10¹⁸ bins plus a sticky bit. Whenever it discards any bins, it has
at least 1 + 5 × 18 = 91 significant digits, enough for the widest
70-digit destination and its guard digit.

The preferred exponent is the lowest input exponent, including zeros,
or the lowest sum of factor exponents for a dot product. Destination
limits can change it. The empty result is +0. All-negative zero terms
give −0 in every mode. Cancellation across signs gives −0 under
`Floor` and +0 otherwise. The [tests](crates/numkit/tests/accumulator_destinations.rs)
check encoded words as well as values and flags.

To select a signed fixed destination, call
`try_finish_fixed::<D>(mode)` on any `ExactSum` or `ExactDot`, or on
either borrowed decimal256 accumulator. Choose `Fixed32` through
`Fixed256` with any compile-time scale, or `Numeric<P, S>` with
1 through 76 digits. Generic callers use `D: Accumulate + DecimalFixed`.
This permits changing the width, scale and decimal precision independently
of the input. For example, at scale −2 the exact sum 9950 rounds to
10000 under HalfEven. That fits `Numeric<3, -2>` and exceeds
`Numeric<2, -2>`. A result outside the destination bounds after rounding
gives `ConversionError::Range` and leaves the total intact.

For a nonzero total, dropping digits from the preferred quantum sets
`ROUNDED` even when all discarded digits are zero. A numerical change
also sets `INEXACT`. Exact zero loses its sign and raises no flags.
The [fixed destination tests](crates/numkit/tests/fixed_accumulator_destinations.rs)
exercise both signed 77-digit endpoints and compare final values and
flags with separately quantized decimal totals.

| Inputs | Available storage |
| --- | --- |
| `Fixed*`, `Numeric`, BID/DPD32 and 64 | Inline `ExactSum` and `ExactDot` |
| BID/DPD96 and 128 | Inline by default, adaptive with `alloc` |
| BID/DPD256 | `SparseSum`, `SparseDot`, `BorrowedSum`, `BorrowedDot` or adaptive exact accumulators with `alloc` |
| `Compact64`, `Scaled96`, `Scaled128`, `Scaled256`, `DotNetDecimal` | Inline `SparseSum` and `SparseDot`. Use `finish_to(scale, mode)` for a requested scale |
| `Decimal` | See the [arbitrary-precision reduction roadmap](docs/roadmap/decimal.md#d5--more-streaming-formats) |

### Decimal256 resource bounds

The stored exponent spans −1,572,932 through 1,572,795. Choose storage
according to the **occupied positions**, including positions retained
after cancellation.

- `SparseSum` and `SparseDot` have space for 32 distinct base-10¹⁸
  positions by default. Change the const capacity to suit the workload.
  Exhaustion returns `Range` without committing the insertion or merge.
- Borrowed storage covers the full span. Reserve `BorrowedSum::<Bid256>::WORDS`
  (174,768 `i64` words, 1.33 MiB) or `BorrowedDot::<Bid256>::WORDS`
  (349,535 words, 2.67 MiB). DPD uses the same sizes. Construction clears
  the required prefix. Keep large buffers off small stacks.
- With `alloc`, adaptive storage starts with 24 inline bins positioned
  by the first nonzero term. A wider span can grow onto the heap. The
  sum/dot limits in bins are 175/347 for decimal96, 686/1,371 for
  decimal128 and the borrowed sizes for decimal256. Allow for both
  buffers during growth. Cloning copies heap storage.

### Arbitrary-precision decimal streams

With `apd`, use `DecimalSum::push(&x)` or `DecimalDot::add_product(&x, &y)`.
Both accumulate exact values. Use `merge(&other)` to combine partitions.
Call `finish_round(&mut context)` to round once, or
`finish_to(scale, &mut context)` to quantize directly. Both update the
context's flags and leave the stream intact. An empty stream gives +0.

Use `with_limits(max_digits, max_bins)` to bound work. The span from the
smallest input exponent to the largest adjusted exponent, inclusive,
cannot exceed `max_digits`. `new()` sets no limits. Count each product as
one exact term, including zeros. A nonzero bin groups stored exponents in a
block of 1,024 places. Merge checks the union of
occupied bins against the receiver's limit before cancellation. Failed
updates preserve the stream. Each bin holds up to the input span plus
20 carry digits for a count of up to `u64::MAX`. Finalization copies the
occupied bins. An unlimited context may expand the full digit span.

### Centered statistics

`Population::Entire` divides by n and requires at least one observation.
`Population::Sample` divides by n − 1 and requires two. Covariance takes
matching lengths. Fixed point keeps the original scale even for squared
units. `std_dev` takes the root **before** rounding the variance. For
0.00 and 0.02 the population variance rounds to 0.00 while the standard
deviation is exactly 0.01.

For one pass use `ExactVariance<T, N>` or `ExactCovariance<T, N>`. Push
rows and merge states in any order. Query a state repeatedly with different
modes or population choices. Each of two or three columns reserves 24
bytes per position plus metadata and padding. The default 16 positions
cover fixed scales. Varying exponents may need more. Exhaustion or a count
above `u64::MAX` gives `Range` before mutation. Merge into a larger state
to retry. For replayable inputs, slice methods use bounded workspace.

### Rational and decimal statistics

With `apr`, use [`RationalVariance` or `RationalRegression`](crates/numkit/src/rational/big/moments.rs)
or [`RationalHigherMoments`](crates/numkit/src/rational/big/moments/higher.rs).
All three accept borrowed `Rational` values with `push` and borrowed `Decimal`
values with `push_decimal`. Finite decimals contribute their exact values.
Either zero sign contributes zero and counts as an observation. A pair
always enters the regression together. Use `merge` to combine partitions
and `clear` to reset the observations while preserving the bit limit.

- `RationalVariance` stores Σx and Σx². Query `mean()`, `variance(population)`
  and `std_dev(population)`.
- `RationalRegression` adds Σy, Σy² and Σxy. The `x()` and `y()` views
  expose each column's statistics. Query `covariance(population)`,
  `slope()`, `intercept()` and `correlation()` on the paired stream.
- `RationalHigherMoments` also stores Σx³ and Σx⁴. `third()` and `fourth()`
  return population central moments. `skewness(population)` uses the
  Fisher–Pearson correction for samples of at least three.
  `excess_kurtosis(population)` applies the sample bias correction from
  four observations. Both reject zero variance. `lower()` borrows the
  state for mean, variance and standard deviation.
- Standard deviation, skewness and Pearson correlation return exact `QuadraticSurd`
  values. Use `as_rational()` to detect a rational answer. All other
  statistics return `Rational`. Use `to_decimal` with a context to round
  a rational result once.

The covariance numerator Dxy = n Σxy − Σx Σy divides by n² for the
population and n(n − 1) for a sample. Repeating an axis gives Dxx or
Dyy. The slope is Dxy / Dxx, the intercept is (Σx² Σy − Σx Σxy) / Dxx
and the correlation is Dxy / √(Dxx Dyy). All operations are exact.
Empty input and a sample correction with one row give `Invalid`. A
constant x gives `DivisionByZero` for the fit. Correlation needs both
columns to vary. Constant columns still have a defined covariance.

Nonfinite observations give `NonFinite`. A nonzero decimal can require
a large power of ten even with a short coefficient. The default state leaves
rational component sizes unbounded. In particular, coprime input denominators
can multiply, and the square sums can require twice as many denominator bits as
the sums.

For untrusted inputs, choose `with_max_bits(b)` with b > 0. A nonzero
fraction whose components fit b bits lies in magnitude between 2⁻ᵇ and
2ᵇ. A decimal with adjusted exponent outside [−b, b] therefore fails
before power-of-ten expansion. The exact bit check applies to each
reduced input and to each reduced stored sum. A merge checks its new
sums against the receiving state's limit. Scratch arithmetic, existing
input coefficients and final answers can exceed this limit. Different
partitions can encounter different intermediate limits. Successful
reductions agree. Size violations and counts above `u64::MAX` give
`Range`. Every failed update preserves the entire state.

For nonnegative weights, [`RationalWeightedMoments`](crates/numkit/src/rational/big/moments/weighted.rs)
accepts a value and a weight per row. A zero weight counts toward `len()`
and both inputs still undergo validation. With W = Σw and Q = Σw², use
`mean()`, `variance()`, `third()` and `fourth()` for the weighted mean
and the next three population central moments. These require W > 0.
The two sample variance conventions divide Σw(x − μ)² differently.

- `frequency_variance()` divides by W − 1. Each weight must be an
  integer repetition count and W must be at least two.
- `reliability_variance()` divides by W − Q/W. Use this for fixed
  relative weights on independent, identically distributed observations.
  At least two rows must have positive weight. Scaling all weights by
  the same positive factor preserves this answer and the Kish effective
  sample size W²/Q.

The same input and growth limits apply to both fields and all six
stored sums. [Tests](crates/numkit/tests/weighted_moments.rs) compare
explicit replication and two-pass centering across partitions.

[Tests](crates/numkit/tests/rational_moments.rs) compare partitions
against [Python Fraction references](tools/rational_moments.py) computed
by subtracting the means in a separate pass.

```sh
python3 -B tools/rational_moments.py > crates/numkit/tests/rational_moments.txt
cargo test --locked --features apd,apr --test rational_moments
```

### Higher central moments

Use `ExactHigherMoments<T, N>` with any bounded decimal format. Call
`push(x)` or combine partitions with `merge(&other)`. The methods `third()`
and `fourth()` compute the population means of the cubed and fourth-power
deviations from the exact mean. They preserve the input format and scale.
The `_round` forms return final flags and the `_exact` forms reject
inexactness. Empty input gives `Invalid`. A constant series gives zero.

Let Sⱼ = Σxʲ. For k = 3, 4 the [kernel](crates/numkit/src/reduction/moments/stream/higher.rs)
forms Tₖ exactly and divides by nᵏ.

- T₃ = n²S₃ − 3nS₂S₁ + 2S₁³
- T₄ = n³S₄ − 4n²S₃S₁ + 6nS₂S₁² − 3S₁⁴

The four columns store S₁ through S₄. Each allows N occupied base-10¹⁸
positions, including cancellations, using 24N bytes plus metadata and
padding. Each temporary polynomial also has N positions. A nonfinite
input gives `NonFinite`. Count overflow or insufficient capacity gives
`Range` without changing the state. Widely separated exponents may fill
a temporary even if the inputs fit. Merge into a larger state to retry.

Per row, normalize each power to signed digits below 10¹⁸ in magnitude.
At `u64::MAX` rows each column digit is still below 2¹²⁴. Before multiplying
columns, normalize again. Each product is then below 10³⁶. Carry after
each addition, using signed remainders to keep empty gaps sparse. A
carry never increases the sum of absolute contributions weighted by
position. For fixed scale, coefficients have at most 77 digits and n
at most 20. Even summing the absolute terms of T₄ takes at most
4(77 + 20) + 2 digits plus 4 × 17 places of alignment. The default
64 positions suffice. Four divisions by n consume at most eight of
the fourteen leading positions retained after cancellation. Six positions
give at least 91 significant digits, enough for a single final rounding.

[Tests](crates/numkit/tests/higher_moments.rs) check partitions, permutations,
maximum counts, sparse cancellation and independently centered
[Python fractions](tools/higher_moments.py).

### Skewness and excess kurtosis

On `ExactHigherMoments`, pass `Population::Entire` or `Population::Sample`
to `skewness` and `excess_kurtosis`. The `_round` forms take the rounding
mode last and report final flags. The `_exact` forms reject loss of
precision. The result retains the input format and scale. Empty input or
insufficient sample size gives `Invalid`. A constant series then gives
`DivisionByZero`.

Let mₖ be the population mean of the kth powers of the deviations, and
Tₖ = nᵏmₖ as in [higher central moments](#higher-central-moments).

- Population skewness g₁ = m₃ / m₂^(3/2). Adjusted Fisher–Pearson
  sample skewness is √(n(n−1)) g₁ / (n−2) for n ≥ 3.
- Population excess kurtosis g₂ = m₄ / m₂² − 3. Bias-corrected sample
  excess kurtosis is (n−1)((n+1)g₂ + 6) / ((n−2)(n−3)) for n ≥ 4.

[Standardization](crates/numkit/src/reduction/moments/stream/higher/shape.rs)
uses T₂, T₃ and T₄ without rounding. Skewness has the sign of T₃ and
squared magnitude T₃² / T₂³ before sample correction. The excess numerator
is T₄ − 3T₂² over T₂². For sample excess it becomes
(n−1)((n+1)T₄ − 3(n−1)T₂²) over (n−2)(n−3)T₂². The count is widened
before adding one. Even summing absolute contributions, the largest
fixed-scale polynomials occupy at most 8 × 20 count digits, 6 × 77
coefficient digits, two extra digits for small factors, and 6 × 17
alignment places. This fits 41 radix positions.

Estimate the quotient from below. For skewness take integer square roots
of the two leading prefixes separately. Each truncated root retains at
least 82 significant digits. Normalizing each operand to [1, 10) before
division gives absolute errors below 10⁻⁸¹ for either truncation or upward
rounding. The normalized quotient error is below 11 × 10⁻⁸¹, so flooring
to 80 decimal places can miss at most two units. Certify the last digit
and exactness by comparing the original polynomials against the candidate
and its successors. Square the trial for skewness. It and its square fit
20 radix positions. At one residual position each trial digit pairs
with at most two denominator digits. Hence fewer than 42 digits below
10¹⁸ contribute to any signed 128-bit bin.

[Tests](crates/numkit/tests/standardized_moments.rs) check the corrections
and rounding against independently centered [Python fractions](tools/standardized_moments.py)
and exact midpoint comparisons, including series whose variance or fourth
moment would round to zero or infinity.

### Logistic regression

With `solve`, use [weighted Bernoulli logistic regression](docs/math/logistic.md)
for up to 64 predictors. Specify any intercept and per-column quadratic
penalties explicitly. The fit reports the last
accepted coefficients, gradient, deviance, penalty and L-BFGS stopping
reason. Request both probabilities directly to retain small tails.

### Poisson regression

Use [Poisson regression with exposure](docs/math/poisson-regression.md)
for counts collected over different observation windows. The `solve`
feature supplies `fitting::poisson::fit`. Each row can carry a separate
exposure and nonnegative weight. The log-link model shares the logistic
optimizer limits and reports the expected count for a new exposure.

### Linear regression

For least squares on bounded formats, use `ExactRegression<T, N>` and
`push(x, y)`. Read the fitted line y = ax + b with `slope()` and
`intercept()`. The `_round` variants take a rounding mode and report
the final flags. The `_exact` variants reject loss of precision. Empty
input gives `Invalid`. Constant x, including one row, gives
`DivisionByZero`. Constant y with varying x gives a horizontal line.

For n rows, let D = n Σx² − (Σx)². The coefficients are independent
quotients. Even if the slope overflows, the intercept can be exact.

- a = (n Σxy − Σx Σy) / D
- b = (Σx² Σy − Σxy Σx) / D

Each state stores five sparse columns for x, y, xy, x² and y². The
capacity N defaults to 16 positions per column. The same storage,
merge and failure rules as [centered statistics](#centered-statistics)
apply. Pushing a nonfinite pair gives `NonFinite`. Count or capacity
overflow gives `Range`. All failures preserve the state.

[Finalization](crates/numkit/src/reduction/moments/stream/regression.rs)
accumulates products of signed column digits in bounded windows.
A digit has magnitude below 2¹²⁴, so the product fits 248 bits.
For each occupied window a determinant visits at most 2N² products.
After cancellation a truncated operand retains at least 91 leading
digits. At 80 decimal places in the normalized quotient, the combined
prefix uncertainty is below one unit. The weighted mean kernel estimates
from below. If either operand lost digits, exact comparisons with the
estimate and its successor determine the quotient prefix and sticky bit
before the destination rounds.

### Pearson correlation

Use `ExactRegression::correlation()` for Pearson's r, or
`correlation_round(mode)` and `correlation_exact()` for explicit rounding
and exact-only results. Empty input gives `Invalid`. A constant column
on either axis gives `DivisionByZero`. Population and sample factors
cancel. The final result has the input type and scale. For instance,
an integer destination rounds 0.5 to 0 with ties to even.

Write Dxy = n Σxy − Σx Σy, and define Dxx and Dyy by repeating an axis.
[The kernel](crates/numkit/src/reduction/moments/stream/regression/correlation.rs)
computes Dxy / √(Dxx Dyy) with a single final rounding. Eleven leading
base-10¹⁸ bins supply at least 181 digits before the integer square root,
so a truncated root retains at least 91 digits. The same quotient estimate
as for regression applies. Compare Dxy² with q² Dxx Dyy to certify a trial
magnitude q, including exact equality. This resolves a correlation just
inside ±1 even if the difference is smaller than the working precision.

Each signed column digit has magnitude below 2¹²⁴ even after summing
`u64::MAX` rows. The count itself fits one factor. A product therefore
occupies at most five base-10¹⁸ positions. All input exponents fit the
signed 32-bit scale range up to sign. Even after doubling that range for
products and allowing 154 coefficient digits, there are fewer than 2³⁰
possible positions. For each of the two products in a determinant,
each digit of the first factor pairs with at most five digits of the
second at a given output position. A raw determinant digit is therefore
below 10 × 2³⁰ × 10¹⁸ < 2⁹⁴ in magnitude.

Two such digits multiply in 188 bits. Split q into three base-10³⁶
digits before squaring. Each of the five square coefficients is below
3 × 10⁷² < 2²⁴¹, so even a scaled product fits 429 bits. Allowing ten
positions for each aligned product, a residual bin receives at most
6 × 10 × 2³⁰ contributions below 10¹⁸. Their sum fits a signed 128-bit
bin with room for carry.

Finalization uses fixed scratch space. Let B be the maximum number of
occupied 32-position windows in a determinant and W the maximum for a
product or residual. Each output pass replays up to B² window pairs,
with O(N²) work to refill a window for N occupied positions per column.
The resulting O(W B² N²) worst case can be expensive for widely scattered
samples. Large empty exponent gaps are skipped.

### Exact hypothesis tests

With `stats`, [`inference`](crates/numkit/src/inference.rs) computes
rational p-values without rounding individual probabilities. Choose
`Alternative::Less`, `Greater` or `TwoSided`. One-sided tails include
the observed count. The two-sided test adds all outcomes whose null
probability is at most the probability of the observed count, including
ties.

- `fisher_exact([[a,b],[c,d]], alternative)` conditions on both margins
  of a 2 × 2 count table and tests independence. `Greater` uses the
  upper tail of a. For `[[6,2],[1,4]]`, the upper tail is 37/429 and the
  two-sided probability is 4/39. Doubling the upper tail would give
  a different result.
- `sign_test(&x, &y, alternative)` compares paired observations, discards
  ties and counts the positive and negative differences. Under the null
  each untied sign is independent and equally likely. `Greater` uses the
  upper tail of the positive count. No untied pairs gives `Invalid`.

The table total or number of untied pairs must fit in `u32`. For
untrusted inputs, choose application limits on the margins and sample
lengths. Even a four-cell table can require a long support sweep and
large integer allocations. See the [work bounds](docs/math/discrete.md#exact-hypothesis-tests).
The [tests](crates/numkit/tests/inference.rs) include exhaustive small
samples, exact reference fractions checked against SciPy and tables
whose total equals `u32::MAX`.

### Rank correlation

With `stats`, [`rank::spearman` and `rank::kendall_tau_b`](crates/numkit/src/rank.rs)
take two paired slices of decimals or rationals. The columns may have
different types. Numerical equality defines ties, including opposite
signs of zero and equal values at different scales. Both functions leave
the inputs unchanged and use O(n log n) comparisons and O(n) extra words.

The result is an exact `QuadraticSurd`. Use `as_rational` to check for a
rational result or `to_f64` to round once to binary64. For a decimal
result, call `enclose` at extra precision and use `try_round_with` on
that interval. If the endpoints disagree, increase the working precision.

- Spearman's ρ is the Pearson correlation of the midranks. For a tie
  block starting at zero-based position s with length k, the doubled
  centered rank is 2s + k − n. The common factor of two cancels.
- Kendall's τ-b is (C − D) / √(X Y). C and D count concordant and
  discordant pairs. X and Y count pairs with distinct x and distinct y
  respectively. A Fenwick tree counts smaller and larger y values only
  among rows with smaller x. Inserting each x tie group after all its
  queries excludes pairs tied on either axis from C and D.

Empty or unequal lengths give `Invalid`, nonfinite observations give
`NonFinite` and either constant column gives `DivisionByZero`. Scratch
reservation failure or a doubled centered rank sum of squares exceeding
`i128` gives `Range`. Each square sum is below n³, so n ≤ 2⁴² is safe.
Normalization uses exact rational products even when these exceed `i128`.

## Exact linear state estimation

With `stats`, [`RationalKalman`](crates/numkit/src/kalman.rs) estimates
one or more state components using exact rational arithmetic. Read the
current state with `mean()` and its row-major matrix with `covariance()`.
Construction copies the prior. The prior and process covariances must
be symmetric positive semidefinite, including any noiseless directions.

Call `predict(F, b, Q)` once per time step, then `observe(h, z, r)` for
each scalar reading at that time. Use zero-mean noise independent of the
prior error, with independent process and sensor errors. Correlated
measurement errors require a change of model before sequential updates.
The row-major matrices F and Q represent the transition and process
covariance, b is a known offset, h is one observation row, z is the
observed value and r is its nonnegative noise variance.

```text
prediction      μ ← Fμ + b            P ← FPFᵀ + Q
innovation      v = z − hμ            S = hPhᵀ + r     K = Phᵀ / S
observation     μ ← μ + Kv            P ← P − K(hP)
```

`observe` returns v, S and K as `residual`, `variance` and `gain`.
A noiseless observation can make P singular. If S is zero, the gain is
undefined and the method returns `DivisionByZero`, even for a consistent
repeat of that observation. When S is positive, the updated covariance
is the Schur complement in the joint state and measurement covariance,
so it remains positive semidefinite.

State dimensions and rational component widths are limited only by
available memory and size arithmetic. Size overflow or failure to
reserve state buffers gives `Range`. An incorrect shape, negative
variance or invalid covariance gives `Invalid`. Every error retains the
prior state.
Prediction and validation cost O(n³) rational operations per call, and each
measurement costs O(n²). Both use O(n²) storage. The
[tests](crates/numkit/tests/kalman.rs) include independent joint estimates,
principal minors and singular observations.

## Polynomials and samples

With `solve`, [`Decimal::gauss_kronrod`](docs/math/gauss-kronrod.md)
integrates a callback over finite limits. Each panel shares its 15
interior samples between two rules. The solver computes nodes and
weights beyond the table's 64-digit output precision and accepts
separate split and evaluation budgets. Inspect the stopping reason,
evaluation count and heuristic error indicators before using the estimate.

- [`Polynomial::new`](crates/numkit/src/polynomial.rs) borrows coefficients in descending
  order and retains leading zeros. `try_polyval_with_derivative` returns the
  value and slope. Decimal Horner steps use fused multiply-add. With
  `apr`, `Polynomial<Rational>` evaluates both quantities exactly.
- [`RationalPolynomial`](crates/numkit/src/polynomial/rational.rs) owns
  exact coefficients with `poly`. Use `from` on a borrowed rational
  polynomial or `try_from` on a decimal polynomial. Conversion strips
  leading zeros and discards decimal quantum and zero signs. The empty
  vector represents zero. Use `as_polynomial` to borrow the result.
  Arithmetic includes `derivative`, `integral(constant)` and long division.
  The zero polynomial as divisor gives `DivisionByZero` through `checked_div`,
  `checked_rem` and `checked_div_rem`. The `/` and `%` operators panic.
- [Rational root isolation](docs/math/rational-isolation.md) uses
  `RationalPolynomial::isolate_real_roots` or a reusable
  `RealRootCounter::isolate`. Supply a closed rational range, a
  nonnegative target width and a bisection budget. Every returned point
  or open interval has exact counts, including unresolved clusters.
  Use `isolate_all_real_roots` to derive a search interval from the
  coefficients.
- [Exact real root counts](crates/numkit/src/polynomial/rational/sturm.rs)
  use `real_root_counter()` on a nonzero rational polynomial. Reuse its
  signed integer Sturm chains for open, closed and unbounded rational
  ranges. The result gives both distinct and multiplicity-weighted counts.
  Construction can store quadratically many integers of growing size.
  [Tests](crates/numkit/tests/sturm_counts.rs) cover repeated endpoints,
  clusters separated by 10⁻²⁵⁰ and the Wilkinson perturbation.
- [Exact disk counts](docs/math/complex-roots.md#certifying-the-number-of-roots-in-a-disk)
  use `RationalPolynomial::count_roots_in_disk` with a rational center
  and radius. `Certified(k)` counts multiplicities and excludes boundary
  roots. `BoundaryRoot` reports a root on the contour.
- [Exact rectangle counts and isolation](docs/math/complex-roots.md#exact-rectangle-counts-and-isolation)
  use rational corners and reject roots on the initial contour.
  `RationalPolynomial::isolate_roots_in_rectangle` preserves distinct
  and weighted counts even when the global cut budget runs out.
  Isolation accepts degree up to 16, input components up to 256 bits
  and at most 128 attempted lines.
- [Exact basis conversions](crates/numkit/src/polynomial/rational/basis.rs)
  use `to_lagrange` and `from_lagrange` for values in caller node order.
  `to_newton` and `from_newton` use the same n distinct rational nodes,
  with n coefficients in descending degree including leading zeros.
  The degree-k basis element uses the first k linear factors `(x − node)`.
  Both conversions reject repeated nodes, mismatched lengths or fewer
  nodes than power coefficients with `Invalid`. Empty grids represent zero.
  `to_chebyshev` and `from_chebyshev` use descending first-kind coefficients
  with a full constant term. Conversions use at most quadratic work and
  linear storage in rational numbers. Limit degree and bit lengths for
  untrusted input.
- [Maximum error of a supplied polynomial](docs/math/uniform-error.md)
  uses `RationalPolynomial::uniform_error_bounds` on a closed rational
  interval. A centered Chebyshev bound is available at zero steps.
  Each bisection halves the error gap by exact Sturm level tests.
  The degree limit is 16.
- For a [rational approximant](docs/math/uniform-error.md#rational-approximants),
  `target.quotient_error_bounds(&p, &q, domain, steps)` bounds the maximum
  of |target − p/q|. The denominator must be nonzero over the entire
  domain, including at points where the numerator also vanishes.
- Dense products of similar lengths use Kronecker substitution when packing
  is economical. Clearing denominators lets one large integer product give
  the whole convolution. Short, sparse, unbalanced or expensive-to-pack
  inputs use schoolbook multiplication. The [polynomial benchmark](docs/math/rational-polynomial-products.md)
  compares the operator with schoolbook and coefficient Karatsuba,
  plus Kronecker packing with BigUint or forced NTT multiplication.
  Timings include denominator clearing and reduction.
- `checked_mul_with_max_bits` and `checked_div_rem_with_max_bits` cap the
  absolute numerator and denominator of each input and each stored
  coefficient after reduction. A zero limit gives `Invalid`. Exceeding
  the limit gives `Range` even if later terms would cancel. Capped
  multiplication uses schoolbook order. Limit degrees separately. These
  caps do not bound temporary storage or apply to other operations.
- Monic `gcd` and `resultant` use fraction-free subresultant remainders.
  The resultant of `x - a` and `g` is `g(a)`. A zero input gives zero
  and two nonzero constants give one. `square_free_factorization` returns
  the leading coefficient and pairwise coprime monic factors grouped by
  multiplicity. Constants have no factors and zero returns `None`.
- [Exact composition and reversion](crates/numkit/src/polynomial/rational/series.rs)
  use descending powers. `f.compose(&g)` gives `f(g(x))`.
  `f.compose_truncated(&g, n)` keeps only powers below `n` throughout
  Horner substitution. If `g(0) ≠ 0`, even the highest outer terms can
  affect the constant, so the full outer polynomial is used.
  `f.revert_series(n)` requires `f(0) = 0` and `f′(0) ≠ 0` and gives the
  two-sided inverse modulo `xⁿ`. Orders 0 and 1 give zero on valid input.
  Lagrange inversion takes at most cubic work in rational operations
  and linear scratch space. A linear input needs no order-sized storage.
  Otherwise, failure to reserve the coefficient buffers gives `Range`.
  Limit the order and coefficient sizes for untrusted inputs. Arithmetic
  can still exhaust memory. These formal identities give no analytic
  remainder bound.
- [`try_polyroot`](crates/numkit/src/roots.rs) needs opposite endpoint signs or an exact
  endpoint root. Check `RootBracket::stop`. Only `RootStop::Exact` certifies
  a zero. An uncertain sign, exhausted resolution or an iteration limit
  leaves a bracket. It can contain multiple roots.
- With `poly`, [`Polynomial<Decimal>::complex_roots`](crates/numkit/src/complex_roots.rs)
  estimates all roots of a real polynomial. Choose simultaneous
  Aberth–Ehrlich or Durand–Kerner iteration. Arithmetic precision and
  available storage bound the work. The [comparison and limits](docs/math/complex-roots.md)
  explain why small residuals alone cannot certify a root count.
- [Exact cluster certificates](docs/math/complex-roots.md#certifying-clusters-from-estimates)
  use `complex_roots::Report::certify` on the supplied decimal polynomial
  or `RationalPolynomial::certify_root_estimates` on exact inputs. Each
  connected group of k disks contains k roots counting multiplicities.
  Supply one distinct estimate per root counted with multiplicity.
  Exact rational arithmetic and available storage bound certificate work.
- With `poly`, [`Polynomial<Decimal>::isolate_roots`](crates/numkit/src/roots/isolate.rs)
  searches a closed interval without a sign-change requirement. Only
  `IsolationStop::Complete` proves a full count. Examine `unresolved` for
  possible multiple roots and regions left over at the subdivision limit.
  The [isolation argument and limits](docs/math/root-isolation.md) cover
  exact sign variations, endpoint multiplicities and the Horner fallback.
- With `solve`, [`Decimal::brent` and `Decimal::chandrupatla`](crates/numkit/src/brent.rs)
  accept a continuous function, a sign bracket, working precision, an
  absolute width tolerance and a budget for interior evaluations.
  Brent uses step-size tests. Chandrupatla checks the shape of the last
  three samples before inverse quadratic interpolation. The
  [trial sequence tests](crates/numkit/tests/chandrupatla.rs) include
  a comparison with SciPy. Both return `BracketedRoot` with a
  `BracketStop` reason, aliases of `BrentRoot` and `BrentStop`. Interpolation
  falls back to bisection. The result includes the final bracket, the
  better endpoint and its signed residual. `BrentStop::Zero` reports a
  callback zero, which can arise from rounding. Root containment depends
  on reliable callback signs. The [tests](crates/numkit/tests/brent.rs)
  check uniqueness separately for `cos(x) − x` on [0, 1].
- With `solve`, [`ode::solve`](crates/numkit/src/ode.rs) integrates nonstiff
  decimal systems forward or backward using the Bogacki–Shampine 3(2)
  pair. Inspect the stopping reason before using the last accepted state.
  The [method and examples](docs/math/ode.md) distinguish the local error
  estimate from the accumulated error at the target.
  For stiff systems,
  [`ode::solve_stiff`](crates/numkit/src/ode/stiff.rs) uses a supplied
  dense Jacobian and linearly implicit Euler step doubling. Its workspace
  grows with the square of the dimension. Each trial needs up to three
  joint evaluations and pivoted solves. A zero pivot rejects the trial
  and halves the step. The [tests](crates/numkit/tests/stiff.rs) cover
  stability, singular retries and the attempt budget.
- `try_interpolate` evaluates or extrapolates a line through two points.
  For multidimensional grids with `solve`, [`MultilinearTable`](crates/numkit/src/reduction/grid.rs)
  borrows rational axes and a flat row-major array of values. Each axis
  may increase or decrease independently. `at` rejects out-of-domain
  queries, `extrapolate` extends the boundary cell, and `at_decimal`
  rounds only the final value. `at_with_gradient` uses the increasing
  side at interior knots. The [tests](crates/numkit/tests/multilinear.rs)
  cover mixed axis order, eight dimensions and one-sided gradients.
  For repeated one-dimensional queries use `LinearTable::new` on ordered points. `at`
  searches by bisection and rejects out-of-domain queries.
- With `solve`, [`CubicSpline`](crates/numkit/src/reduction/pchip/spline.rs)
  interpolates ordered rational points. Use `natural` for zero endpoint
  curvature or `clamped` to specify endpoint derivatives. Both give continuous
  second derivatives. The `akima` constructor uses local secants and shares
  first derivatives. All three reject extrapolation and can overshoot.
- With `solve`, [`BSpline`](crates/numkit/src/reduction/bspline.rs)
  evaluates exact rational controls on a nondecreasing knot sequence.
  It accepts arbitrary degrees within available memory. At jumps it uses
  the right-hand polynomial, except at the last endpoint. The
  [B-spline notes](docs/math/bspline.md) cover multiplicities and one-sided
  derivatives.
  [`TensorBSpline`](crates/numkit/src/reduction/bspline/tensor.rs)
  extends these rules to exact values and gradients in one or more
  dimensions within available memory.
- With `solve`, [`PchipTable`](crates/numkit/src/reduction/pchip.rs) borrows
  ordered `Rational` points and stores one exact slope per knot. The cubic
  pieces preserve monotonicity and share a first derivative at each knot.
  `at` and `at_with_derivative` accept both endpoints and reject extrapolation.
  Construction takes linear time in rational operations. Each lookup uses
  binary search and exact arithmetic, so fraction sizes can grow.
- With `solve`, [`BarycentricTable`](crates/numkit/src/reduction/barycentric.rs)
  fits one polynomial to distinct rational coordinates in any order.
  Use `at` or `at_with_derivative` on the closed domain and `at_decimal`
  for one final context rounding. The [interpolation notes](docs/math/barycentric.md)
  cover Chebyshev grids, exact weights and component growth.
- `try_integrate` uses equally spaced samples. `Quadrature::Trapezoid`
  takes at least two and `Simpson` takes an odd count of at least three.
  Negative spacing reverses direction. One final rounding applies to the
  weighted formula. The sampling error remains.
- With `special`, [`Decimal::tanh_sinh`](docs/math/tanh-sinh.md) samples
  strictly inside finite bounds. It accepts reversed limits, a working
  precision, an absolute tolerance and separate limits on refinements
  and evaluations. Inspect the stopping reason and the last complete
  estimate. The tail, grid change and roundoff indicators are heuristic.
- With `solve`, [`Interval<Decimal>::integrate_range`](crates/numkit/src/adaptive.rs)
  uses a caller-supplied range bound over each entire subinterval. It sums
  panel lengths times those bounds exactly. Both stopping reasons retain
  an enclosure of the integral. Only `IntegralStop::Tolerance` guarantees
  the requested width.
- With `solve`, [`Decimal::integrate_simpson`](docs/math/verified-integral.md)
  encloses a signed integral given point enclosures and a bound on the
  continuous fourth derivative over each closed panel. It reuses samples,
  bisects the widest contribution first and retains certified bounds even
  on a split budget stop.
- With `solve`, [`Decimal::integrate_boole`](docs/math/verified-boole.md)
  uses five samples and a bound on the continuous sixth derivative
  over each closed panel. It retains the signed remainder and reuses
  parent samples. Each split adds four value and two derivative calls.

### Nonlinear systems

With `solve`, [`nonlinear::Options`](crates/numkit/src/nonlinear.rs)
solves simultaneous decimal equations using a dense Jacobian. Use
`newton` with a Jacobian callback or `broyden` with an initial
Jacobian estimate. Workspace grows with the square of the dimension.
Both use row pivoting and halve the proposed step until the largest
absolute residual decreases or the search stops. Check `Report::stop`
and the [stopping cases](crates/numkit/tests/nonlinear.rs). A small
residual alone cannot certify existence or uniqueness.

### Bounded minimization

With `solve`, [`Decimal::brent_minimize`](crates/numkit/src/minimum.rs)
searches a closed interval using safeguarded parabolic interpolation
and golden-section steps. It returns the best sampled argument, its
cached value, the remaining interval and a stopping reason. The method
evaluates both endpoints, once for a singleton, plus at most the given
number of interior trials. See the [algorithm and assumptions](docs/math/minimum.md)
before interpreting the interval as a bound on a minimizer.

### Safeguarded root finding

With `solve`, [`Decimal::secant`, `Decimal::newton` and
`Decimal::halley`](crates/numkit/src/brent/safeguarded.rs) use the same
sign bracket and interior trial budget as [Brent's method](crates/numkit/src/brent.rs).
Supply a function value, a pair with the first derivative, or a triple
with both derivatives, respectively. Unusable steps and two consecutive
slow interpolations trigger bisection. Root containment requires continuity
and reliable callback signs. The [tests](crates/numkit/tests/safeguarded.rs)
check trial locations, progress safeguards and exact squares at the final
endpoints.

## Directed elementary functions

On BID and DPD, append `_round` and pass the mode last to receive
`(value, Status)`. `sin_cos_round` returns a pair of these results.
`InterchangeContext::record` collects the flags. The short forms, such
as `x.ln()`, discard them.

| Bound | Operations |
| --- | --- |
| `DecimalExpRound` | `exp`, `exp2`, `exp10`, `exp_m1`, `exp2m1`, `exp10m1`, `ln`, `ln_1p`, `log2`, `log10`, `log2p1`, `log10p1` |
| `DecimalTrigRound` | `sin`, `cos`, `tan`, `sin_cos`, `sin_pi`, `cos_pi`, `tan_pi`, `asin`, `acos`, `atan`, `atan2`, `asin_pi`, `acos_pi`, `atan_pi`, `atan2_pi` |
| `DecimalHyperbolicRound` | `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` |

For the [IEEE real power](docs/power.md#ieee-754-powr), use `powr_round`
or `InterchangeContext::powr`. The operation rejects negative nonzero bases
even for integer exponents. Exact roots such as 4^0.5 carry no inexact flag.

`DecimalInterchange` and `InterchangeContext` also have
[real roots](docs/math/roots.md#interchange-words) of any nonzero `u32` degree,
`nth_root` and `recip_nth_root`, and [`compound`](docs/math/compound.md#interchange-words),
(1 + x)^n for an `i32` count. These also append `_round` on the words.

The [word kernels](crates/numkit/src/interchange/transcendental.rs) check error intervals
against rounding boundaries. Domain violations and signaling NaNs raise
`INVALID_OPERATION`. Poles of logarithms and `tan_pi` raise `DIVISION_BY_ZERO`. Unresolved
rounding gives a quiet NaN with `INSUFFICIENT_STORAGE` or `Range` from the
nearest-even `try_*` method. The bounds lack a formal proof.

Fixed-point `try_*_round` methods round the computed approximation. A
directed result alone cannot certify an enclosure. Powers that end
within the working precision, such as 4^1.5 and 32^−0.2, round correctly
in every mode, including midpoints. The fixed-width `pow` also resolves
bases next to a short number with a rational power, as in 3.000…01^5
and 3.000…01^−3. Other fixed-width powers and arbitrary-base logs can
round guarded approximations.
The bounded `try_gamma` method uses a guarded approximation. The bounded
`try_erf` and `try_erfc` methods use a guarded fallback when the word
kernel leaves the rounding undecided. Use `try_erfc` directly for small
Gaussian tails.

With `apd`, [`Context::erf` and `Context::erfc`](docs/math/certified-erf.md)
use directed enclosures to settle rounding and status. The [normal
methods](docs/math/normal.md) provide the same guarantee, including
`normal_sf` for the direct upper tail and `normal_pdf` for the density.
See the [decimal scalar rules](docs/math/guarantees.md) for the guarantees
of other allocation-backed operations.

With `special`, the [multivariate normal methods](docs/math/multivariate-normal.md)
require a nonempty mean vector and a positive definite covariance matrix.
The determinant and quadratic form stay exact until log-density
evaluation. Mixed moments round once. Their table needs the product
of `orders[i] + 1` entries, which can grow exponentially in dimension.

The [Wishart law](docs/math/wishart.md) uses a positive definite scale
matrix and real degrees of freedom above the dimension minus one.
Compute densities and log densities on positive definite observations,
or means and covariances of individual matrix entries.

The [log-normal and Weibull methods](docs/math/positive-distributions.md)
provide densities, lower and upper probabilities, quantiles and inverse
survival probabilities. They evaluate small tails directly and refine
outward bounds until the destination value and flags agree or working
storage runs out.

The [Dirichlet law](docs/math/dirichlet-law.md) accepts at least two
dimensions. It checks simplex membership exactly, distinguishes
path-dependent limits from poles, and evaluates the density and log
density. Means, covariances and mixed moments use exact ratios or
directed bounds.

Gamma has poles at nonpositive integers. The Decimal
[gamma family](docs/math/gamma.md) uses directed Stirling bounds and
refines to settle the destination rounding and status.

With `special`, [real Lambert W](docs/math/lambert-w.md) solves w exp(w) = x
on the principal (`Context::lambert_w0`) and lower (`Context::lambert_wm1`)
branches. The general solver reserves 64 digits of headroom below
`Context::MAX_PRECISION`. Unresolved domain or rounding checks signal
`INSUFFICIENT_STORAGE`.

### Large radian arguments

`sin`, `cos`, `tan` and `sin_cos` use radians. `sin_pi`, `cos_pi` and
`tan_pi` reduce half-turns directly. For enormous integer half-turns this avoids large
radian reduction entirely.

| Path | Range |
| --- | --- |
| Bounded, default build | A 33,000-digit table covers stored exponents through 32,840 for coefficients up to 128 bits and 32,790 for wider ones. |
| Decimal256 with `alloc` | A packed reciprocal table adds 662,480 read-only bytes when linked. A 12-word window covers the full finite range. Ambiguous rounding can trigger heap-backed retries. |
| `Scaled96`, `Scaled128`, `Scaled256` with `alloc` | Extended reduction at every scale. |
| `Context` | [Certified reduction](docs/math/certified-trig.md) can compute 2/π on demand. An argument with k integer digits can require about k + p digits at precision p, plus refinement. |

Exhausting a bounded table without a fallback or running out of working
storage signals `INSUFFICIENT_STORAGE` on floating words or contexts.
Checked bounded calls return `ConversionError::Range`.
[Measure the table footprint](tools/trig_size.py) or run
`cargo bench --locked --features alloc --bench fixed`.

### Constant evaluation

Use `source.const_operand()` with `D::const_from_exact` or
`D::const_from_rounded` to convert at compile time. Bounded types expose const
rounding, checked integer division, roots, `try_hypot`, `try_hypot3`,
powers, exponentials, logs, hyperbolic and inverse trig functions.
`try_sin_pi` and `try_cos_pi` are const across builds. With `alloc`,
radian sine, cosine, tangent and paired sine/cosine use runtime calls
on decimal256 and `Scaled*` to support extended reduction.
Use `const_try_erf` and `const_try_erfc` for error functions.

```rust
use numkit::{ConversionError, Fixed64};

type Hundredths = Fixed64<2>;
const ROOT: Result<Hundredths, ConversionError> = Hundredths::from_raw(200).try_sqrt();
assert_eq!(ROOT?.raw(), 141);
# Ok::<(), ConversionError>(())
```

For two products, use `const_cmp_products` and same-encoding
`const_mul_add_mul` or `const_mul_sub_mul` on floating words. Fixed-point
`checked_mul_add_mul` and `checked_mul_sub_mul` take a rounding mode.
Generic trait calls and mixed-encoding fused arithmetic run at runtime.

## Batch arithmetic

[Batch methods](crates/numkit/src/batch.rs) write into caller-owned slices at runtime.
For constant expressions, use scalar methods in a loop.
Check lengths first. `BatchError::Length` leaves all output untouched. On
`BatchError::Row { index, error }` only rows before `index` have changed.
Floating-point arithmetic writes a value and flags for every row, even
on exceptional results.

Fixed point offers `batch_add`, `batch_sub`, `batch_mul`, `batch_div`
and `batch_mul_add`. Pass the mode last when rounding. `Fixed*` and
`Numeric` also support `batch_mul_to`, `batch_div_to` and `batch_rescale`.
`Fixed32`, `Fixed64` and `Fixed128` offer `batch_sum`, checking only
the final total. BID and DPD arithmetic methods use the `_round` suffix.

For `Fixed64` products that drop up to 18 decimal places, a row that
overflows a signed word uses a 128-bit intermediate. Neighboring rows
keep their own fast path. Fused multiply-add rounds only after adding
the aligned third operand. Other scales and rounding with `ZeroFiveUp`
use the scalar methods. Run `cargo bench -p numkit --bench batch` to
compare short slices, ordinary products and columns with wide products.

### Batch parsing

Use `batch_parse_exact`, `batch_parse_quantum` or `batch_parse_round`
on a slice of borrowed fields. Rounded BID and DPD output uses
`(T, Status)` rows. A malformed field gives `ConversionError::Invalid`.
Use scalar `const_parse_*` methods for compile-time input.

After a failure, `error.syntax_error(&fields)` checks only the original
`Invalid` row. Its offset is relative to that field. It returns `None`
for valid syntax, another error or a missing field.

### Packed text output

`batch::format(&values, &mut bytes, &mut offsets)` concatenates `Display`
output. Provide one more offset than fields. Row i occupies
`bytes[offsets[i]..offsets[i + 1]]`. On `FormatError::Capacity`, `written`
counts the usable bytes before the failed row. The formatter stages 128
bytes and can render longer rows twice.

### Vector instructions

On AArch64 the parser uses scalar code. A [test-only NEON scanner](docs/neon-parser.md)
checks 16–32 byte fields on little-endian AArch64 and includes a native
comparison harness.

For WebAssembly targets with SIMD128, enable `-Ctarget-feature=+simd128`
at compile time. The [vector scanner](crates/numkit/src/simd_wasm.rs)
handles an optional sign followed by exactly 16 or 32 ASCII bytes of
digits and at most one decimal point. Exponent syntax and other lengths
use the scalar parser. Without this flag the WebAssembly module can run
on engines without SIMD128. See the [comparison](docs/wasm-parser.md)
for input coverage and timings.

On x86-64, [the SIMD module](crates/numkit/src/simd.rs) isolates the library's unsafe
intrinsics. Parsing prefers AVX-512 VBMI2 for up to 32 bytes after
the sign. If unavailable, it tries [AVX2](crates/numkit/src/simd/avx2.rs)
and then [SSSE3](crates/numkit/src/simd/ssse3.rs). Both handle 16 to 32
bytes after the sign, including a decimal point and a signed exponent of
up to nine digits. Other fields go to the scalar parser. With `std` the crate
detects support at runtime. Without `std` enable features at compile time
only for compatible CPUs. The scalar and const paths use the same syntax
and rounding rules.

See [parser measurements](docs/avx2-parser.md) for a comparison of all
available kernels. The existing `cargo bench --bench batch_parse` compares
individual calls with a batch of short fixed-point fields.

## Interchange with other systems

These codecs operate on one field. The caller owns the schema, buffers,
null markers and framing. Use `PostgresNumeric` for binary NUMERIC on
bounded decimals or `Decimal::to_pg_numeric` and `Decimal::from_pg_numeric`
with `apd`. `PackedDecimal` supports COBOL COMP-3 and Db2 DECIMAL
through 76 digits.

### Arrow decimal scalars

`ArrowDecimal::new(width, precision, scale, order)` accepts 4, 8, 16 and
32 bytes for up to 9, 18, 38 and 76 digits respectively. Both byte orders
and negative scales work. `write` requires an exact fit. `read` returns
`Scaled256`.

### Parquet DECIMAL scalars

`ParquetDecimal` accepts PLAIN INT32/INT64, fixed-length bytes or minimal
variable-length bytes without a length prefix. Supply at most 32 bytes
and 76 digits, with scale between zero and precision. Conversion is exact.

### CBOR decimal fractions

Reserve 42 bytes for `write_cbor_decimal`. `read_cbor_decimal` accepts
one definite-length tag 4 item with a signed 256-bit coefficient and a
scale that fits `i32`. It rejects trailing items, indefinite lengths and
special values.

## Integrations

Cargo features implement traits from other libraries on numkit types.
Separate packages hold [adapters with their own types](integrations/README.md).

- The standalone [MySQL adapter](integrations/mysql/README.md) provides
  exact signed DECIMAL(P,S) columns for SQLx and Diesel. It checks scale
  and precision on both binding and decoding. Use Option for NULL.
- [numkit-bson](integrations/bson/README.md) copies `Bid128` to and from
  BSON Decimal128 without changing a bit. Its `serde` feature supports
  fields in typed documents.
- [numkit-py](integrations/python/README.md) gives Python `Decimal` and
  `Rational` operators, comparisons and elementary functions. Its contexts
  keep the flags and traps of Python's `decimal`.
- PostgreSQL codecs require exact conversion. Fixed point rejects infinity
  and NaN. PostgreSQL loses NaN sign and payload. `postgres-types` and
  `diesel` provide `ToSql` and `FromSql`. `sqlx` supports columns and arrays.
  For query macros name the Rust type, e.g. `SELECT price AS "price: Fixed64<2>" FROM items`.
- [numkit-protobuf](integrations/protobuf/README.md) reads and writes the
  text in `google.type.Decimal` messages for prost. Reading is exact unless
  you pass a rounding mode. The message has no infinities or NaNs.
- `num-traits` integer output truncates. Integer input rounds for floats
  and must fit fixed point exactly. Binary float input rounds the exact
  binary value to nearest even. Rationals accept integers and binary floats
  only if they fit exactly. For decimal-to-decimal conversion use
  `Convert`.
- `num-traits` arithmetic matches the operators. `CheckedMul` and
  `CheckedDiv` on fixed point round to nearest even and return `None` where
  `*` and `/` panic. `Pow<i32>` and `Inv` on floats return IEEE results, and
  like `try_powi` they give NaN for 0⁰.
- `Euclid` and `CheckedEuclid` cover the 21 signed bounded decimals and `Decimal`.
  On fixed point the quotient must fit the scale, so most quotients of a type like
  `Fixed64<-3>` are errors. On floats, `CheckedEuclid` requires exact finite
  results and a quotient that fits at scale zero. `Euclid` otherwise rounds or
  follows the special cases of `f64`.
- `Zero` covers those same 21 formats, `Decimal` and rationals.
  `BigFixed`, `UFixed*` and `UScaled128` have no `num-traits` implementations.
  `One` and `ConstOne` require an exact multiplicative identity. BID, DPD,
  `Compact64`, `Scaled*`, `DotNetDecimal`, `Decimal` and rationals have one.
  A compile-time scale S can store one only when S ≥ 0 and the coefficient
  can hold 10^S. That means S ≤ 9, 18, 28, 38 or 76 for `Fixed32` through
  `Fixed256` respectively, and S < P
  for `Numeric<P, S>`. Both families omit `One`, `ConstOne`, `Num` and
  `Signed` at every scale. Use `parse_exact("1")` to check a particular type.
- Enable `num-traits` explicitly, even with `alloc` or `std`, for all 19
  `FloatConst` methods on BID and DPD. The constants use 7, 16, 25, 34 or
  70 significant digits, rounded to nearest with ties to even. The
  [generator](tools/num_traits_constants.py) uses Arb to separate each
  result from both rounding midpoints. Exact decimal literals are checked
  at compile time. No binary conversion, allocation or runtime parsing is
  involved. The trait returns a value without flags or rounding controls.
  `TAU`, `LOG10_2` and `LOG2_10` round directly. For example,
  `<Bid32 as num_traits::FloatConst>::TAU()` is 6.283185. Adding two
  rounded copies of π gives 6.283186.
- BID and DPD omit `num_traits::float::FloatCore` and `num_traits::Float`.
  Their [integer_decode](https://docs.rs/num-traits/0.2.19/num_traits/float/trait.FloatCore.html#tymethod.integer_decode)
  contract requires exact recovery as a signed integer times a power of two.
  Even 0.1 has no such representation. `num_traits::real::Real` has no
  such requirement but needs `NumCast` and a full math API. Neither trait
  is implemented here. Upstream `Float` and `Real` also require `std`
  or `libm`. Use `DecimalInterchange` for generic decimal operations.
- Some `num-traits` methods share a name with an inherent method that takes
  its operands by value, such as `checked_add`. With the trait in scope,
  `x.checked_add(y)` calls the inherent method for a value `x` and the trait
  method for a reference `x`, as with the primitive integers.
- [numkit-avro](integrations/avro/README.md) reads and writes Avro
  `decimal` fields stored as `bytes` or `fixed`. It checks precision and
  scale against the schema and rescales exactly unless you choose a
  rounding mode.
- [numkit-capi](integrations/capi/README.md) is a C interface to `Bid32`,
  `Bid64`, `Bid128`, `Scaled128` and `Decimal`, built as a static and a
  shared library. Floating-point operations return the value and per-call
  flags. Checked conversions and fixed-point operations return the value and
  an error code. Only the optional `Decimal` interface needs heap storage.
- `arbitrary` and `proptest` favor midpoints, large coefficients, powers
  of ten, trailing zeros and exceptional encodings. Generated `Decimal`
  exponents stay within ±6,200. `rand` samples floating words in [0, 1)
  at steps of `10^(-DIGITS)` and fixed ranges uniformly by coefficient.
- [Rational generators](crates/numkit/src/integrations/rational.rs) use
  component widths W of 32, 64, 128 and 256 bits. With `apr`, `Rational`
  uses W = 512, reaching heap-backed values. Both `arbitrary` and
  `proptest` reduce each generated pair. They cover raw full-width bits,
  shared factors, small integers, signed minima, large denominators and
  neighboring coprime components. The fuzzer consumes one class byte and
  two W-bit components, padding exhausted input with zeros. Property
  strategies can shrink to zero.
- For rationals, `rand`'s `StandardUniform` draws k / 2^(W−1) with k uniform
  from 0 through 2^(W−1) − 1. Each point in this dyadic grid in [0, 1)
  has two source bit patterns because the sign bit is cleared. Reduction
  preserves distinct grid points and their probabilities.
- `bytemuck` provides `Pod` on BID/DPD words, `Fixed*`, `Compact64`,
  raw `Dpd` and `Bits96`. Casts use native byte order. `DotNetDecimal`
  supports `NoUninit` and `Zeroable`. Both it and `Numeric` have invalid
  bit patterns.
- `ctutils` supplies `CtAssign` and `CtSelect` on bounded decimals and
  comparison traits on `Fixed*` and `Numeric`. Raw `Dpd` and `Bits96`
  have `CtEq`. Arithmetic, conversion and text operations take variable
  time. `zeroize` writes the type's zero to the current value. Other
  copies can remain, and a floating zero can have nonzero exponent bits.

## Serde representation

Composite values use fixed-length tuples in both text and binary
formats. Each field uses its own Serde representation.

| Type | Field order |
| --- | --- |
| `Complex` | real, imaginary |
| `Dual` | value, derivative |
| `Interval` | lower bound, upper bound |
| `Ball` | center, radius |
| `QuadraticSurd` | rational part, squared radical magnitude, subtract flag |

Intervals and balls validate both decoded fields. Bounds must be finite
and ordered. Radii must be finite and nonnegative, and centers finite.
A surd encodes a nonzero radical as a positive nonsquare rational.
For a rational result, use zero for the radical and `false` for the flag.
The [tuple tests](crates/numkit/tests/composite_serde.rs) include binary
fixtures and malformed inputs.

Human-readable formats store decimal `Display` strings. Both text and
binary representations carry trailing zeros, signed zeros and diagnostic
digits where supported. Use `#[serde(deserialize_with = "numkit::deserialize_exact")]`
to reject inexact BID or DPD text input.

### Checking older Serde payloads

[Compatibility tests](crates/numkit/tests/serde_compat.rs) read
[the fixture](crates/numkit/tests/serde_compat.tsv) from
[the merge of #438](https://github.com/ericlagergren/numkit/commit/ed4586daa9e83995b52a2098b523695ab7ad19b6).
Each tab-separated row gives a case label, a JSON value and the
full Postcard payload in hexadecimal, including length prefixes.
Malformed rows check rejection in both formats. The two inputs
may be invalid for different reasons. For example, a denominator
of zero in JSON is paired with a noncanonical binary fraction.

The recorded comparison used that baseline and
[`00aa4a379`](https://github.com/ericlagergren/numkit/commit/00aa4a3791705e8fe8e67ad9418f95a6b9c6ce0d)
on Rust 1.94 with Serde 1.0.230, serde_json 1.0.157 and Postcard
1.2.0. Both directions matched for these cases. The evidence
covers only the selected values, revisions and serializers.

Run the local regression with
`cargo test --locked -p numkit --features apd,apr,serde --test serde_compat`.
For a comparison in both directions, run the
[driver](tools/serde-compat.py) from the repository root with
Python 3.12+, Rust 1.94 and both commits in your local Git history.
Choose trusted revisions because the driver builds and runs their code.

```sh
python3 tools/serde-compat.py
```

The driver builds the same probe against the baseline and the
selected commit (default `HEAD`) in temporary directories. Both
builds use their own lockfiles. Each decodes the other's payloads
and checks that local output matches byte for byte. JSON can
canonicalize a redundant DPD declet while Postcard preserves its
original bits. Decoded contexts also run arithmetic to check
trapping, sticky flags, clamping and exact mode.

To inspect the baseline separately, use
`--emit-baseline /path/to/new-file.tsv` with a new path. The
committed fixture stays unchanged.

### Arithmetic settings

`Status` is a u16 bit mask. Bits 0 through 13 are fixed by the
[wire tests](crates/numkit/tests/settings_serde.rs). Unknown bits fail
decoding. `Rounding` uses the variant name as text. Binary codes 0 through
9 denote `HalfEven`, `HalfUp`, `HalfDown`, `Down`, `Up`, `Ceiling`, `Floor`,
`ZeroFiveUp`, `HalfCeiling` and `HalfFloor` in that order.

With `apd` and `serde`, [`Context`](crates/numkit/src/serialization/settings.rs)
is a tuple of version (u8), precision, minimum and maximum adjusted
exponents (i64), clamp and exact booleans, rounding mode, trap mask and
sticky flags. Decoding checks precision and exponent bounds. Non-exact
settings also accept the `Context::wide_workspace` bounds of
`±2 * MAX_EXPONENT`.

| Version | Precision field | Use |
| --- | --- | --- |
| 1 | `u32` | Precisions through 10,000,000. Exact mode also stores 10,000,000 and sets the exact flag. |
| 2 | `(usize, Option<u64>)` | Read only. The decoder ignores the former work limit. |
| 3 | `usize` | Larger finite precisions. |

Decoding an exact context requires the 10,000,000 marker and restores
the target's `Context::MAX_PRECISION`. Before using untrusted settings,
impose application limits on precision and exponent range. Arithmetic
with a valid context can still require substantial memory.

### Binary decimal fields

| Binary decimal field | Byte string, most significant first |
| --- | --- |
| BID or DPD | Raw `to_be_bytes`. Match the original width and encoding when reading. |
| `Compact64` | `to_bits` word |
| `DotNetDecimal` | Four words from `to_bits`, flags first |
| `Fixed*`, `Numeric`, `Scaled*`, `Decimal` | Header, signed exponent, unsigned coefficient or NaN payload |

In the last row, header bits 0–3 count exponent bytes. Bits 4–5 encode
finite (0), infinity (1), quiet NaN (2) or signaling NaN (3). Bit 6 must
be zero and bit 7 carries the sign. Use minimal two's-complement exponent
bytes and minimal unsigned magnitude bytes. Zero needs no bytes. For
example, `Fixed64<2>` stores 123.45 as `01 fe 30 39`. Readers in this group
can change scale or type if the destination fits exactly.

The fixed-point readers accept up to 32 coefficient bytes before
rescaling. For example, the value 1 with 78 decimal places has a
coefficient of 10⁷⁸, which needs 33 bytes. Reading this `Decimal`
payload directly as `Fixed64<2>` fails even though the value fits.
Read it as `Decimal` and use `Fixed64::<2>::try_from_exact` instead.

A nonzero coefficient can absorb a shift at either runtime scale
limit if the result fits exactly. A `Decimal` encoding of
`1e2147483649` decodes as a `Scaled128` with coefficient 10 at scale
`i32::MIN`.
A fractional remainder or overflow fails decoding. Zero payloads still
require a stored exponent of magnitude at most 2³¹.

`Decimal` reads and writes a coefficient or NaN payload of any length. For
untrusted input, set a message size limit in the outer format.
`Decimal::serialize_binary` and `Decimal::deserialize_binary` use this layout
even in text formats.
Serde reads stored exponents up to `2 * MAX_EXPONENT + Context::MAX_PRECISION`
in magnitude in both text and binary formats. `Decimal::from_str` and
`Decimal::from_parts` use the standard limit of `MAX_EXPONENT + Context::MAX_PRECISION`.

### Rational serialization

All five rational types share one format. Text is a reduced fraction or
an integer when the denominator is one. Input follows `FromStr`.

In binary, set the first byte's high bit for a negative value. Its low
seven bits give the numerator length in bytes. A count of 127 introduces
an eight-byte big-endian length for counts of 127 or more. Append the
unsigned big-endian numerator magnitude and then the denominator, with no
leading zero bytes. Thus −2/3 is `81 02 03` and zero is `00 01`. Decoding
rejects unreduced pairs, negative zero, zero denominators, nonminimal
encodings, bad lengths and out-of-range values.

### JSON numbers

With `serde_json`, add `#[serde(with = "numkit::json_number")]` to a field
to emit an unquoted number. The [adapter](crates/numkit/src/json_number.rs) accepts
strings and numbers directly. Use `json_number::option` for nullable fields
and `JsonNumber<T>` for elements of a collection. Writing NaN or infinity
fails. With `apd` alone, `Decimal::from_json` reads a number, quoted
decimal or null.

Deserialize directly from the original JSON text or bytes to preserve
the input digits. Going through `serde_json::Value` can round a fraction
to a binary float and pass newly formatted text to the adapter.
For example, `0.10000000000000000001` can arrive as `0.1`. Even the
default adapter cannot detect a loss that occurred before it received
the text.

Flattened fields and untagged enums can pass binary floats directly.
The adapter rejects those by default. `json_number::shortest` accepts
their shortest round-trip decimal, which may lose digits or trailing zeros.
