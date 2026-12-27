# Rational arithmetic and conversion

[Roadmap](README.md) · [Rational API](../../SUPPORT.md#rational-arithmetic) · [Text and traits](ecosystem.md)

## R1 · Round once to a decimal scale

**Available with `alloc`.** [`Rational::to_decimal_scale`](../../crates/numkit/src/rational/scale.rs)
returns the value and flags. A negative input can round to negative zero.
Negative scales select units larger than one. Absolute scale and output
precision are limited to `MAX_PRECISION`. `decimal_places` and
`is_terminating` inspect the denominator without expanding the fraction.

The [scale tests](../../crates/numkit/tests/rational_scale.rs) include
`1.245 + 1/(3 × 10^100)`. Half-even gives 1.25 directly at scale two.
A 34-digit intermediate loses the excess and gives 1.24. Keep this case
alongside all ten modes, promoted denominators and extreme scales.

## R2 · Change width and inspect components

**Available.** [Width conversions](../../crates/numkit/src/rational/convert.rs) widen via
`From` and narrow via `TryFrom`. Either reduced component can cause
`ConversionError::Range`. The four bounded types use `core`. Narrowing a
`Rational` also accepts a borrow and checks capacity before copying.

[Component iterators](../../crates/numkit/src/rational/big/components.rs) expose unsigned
64-bit words least significant first, without high zero padding. Zero's
numerator is empty. Check `is_sign_negative` separately. `into_parts`
takes ownership of the signed numerator and positive denominator.
[Width tests](../../crates/numkit/tests/rational_width.rs) cover signed minima, full
unsigned denominators and storage transitions. The
[allocation counter](../../tools/noalloc/src/main.rs) checks inspection
and conversion costs.

## R3 · Convert to a bounded decimal

**Available with `alloc`.** All 21 bounded destinations implement
`from_big_rational_round` and `from_big_rational_exact`. The latter
rejects precision loss. The `Rational256` path remains const.

The [quotient calculation](../../crates/numkit/src/rational/scale.rs) keeps 78 digits
toward zero and a nonzero-tail bit. Even the 77-digit destination has
a guard digit. [Destination tests](../../crates/numkit/tests/rational_destinations.rs)
compare all rounding modes with native conversion, integer division
and contexts, including subnormals, carries and 256-bit endpoints.

## R4 · Approximation

**Available.** All widths accept finite `core::ops::Bound::Included` or
`Excluded` endpoints in `simplest_between_bounds`. Empty and unbounded
intervals return `ConversionError::Invalid`. Excluding an endpoint can
push the simplest fraction outside a bounded type's range. The original
`simplest_between` still takes two closed endpoints.

With `alloc`, `Rational::from_continued_fraction` evaluates a finite,
nonempty expansion exactly. The first term can be any integer. Later
terms must be positive, including an optional final one. For untrusted
input, `from_continued_fraction_with_limit` caps the term count. Limit
the size of each term separately. The [reconstruction tests](../../crates/numkit/tests/rational_continued_fraction.rs)
cover signed round trips, invalid tails and budget exhaustion.

`Rational::limit_denominator_big` takes a positive `BigUint` cap.
`limit_denominator_big_round` also accepts a `RationalRounding` mode.
The [approximation tests](../../crates/numkit/tests/rational_approx.rs)
cover exhaustive small searches, ties, full unsigned denominators and
caps up to 1,024 bits.

## R5 · Binary floating point

**Available for exact input and rounded output.** `from_f32` and `from_f64`
decode the exact finite value, map both zeros to 0/1 and reject nonfinite
inputs. `to_f32` and `to_f64` round an exact fraction directly to a binary
significand and report exactness.

**Proposed after R4.** Find the simplest fraction that round-trips. Include
a midpoint only when the target wins that tie. Rounded output could also
report its direction.

Test both interpretations of `0.1_f64`, powers of two, subnormals,
overflow thresholds and finite bit-pattern round trips. Use MPFR for
rounding and exhaustive small-denominator searches for simplicity.

## R6 · Fused arithmetic

**Available across all five widths.** The [fused kernels](../../crates/numkit/src/rational/fused.rs)
compute multiply-add, multiply-subtract, multiply-divide, sums and
differences of products, and exact product comparisons. For example,
`x.checked_mul_sub(two, x)` returns `x` even when `x.checked_mul(two)`
overflows. A zero divisor returns `ConversionError::DivisionByZero`.

On bounded values, the `checked_*` methods reduce before narrowing.
The corresponding `*_round` methods apply a `RationalContext` budget
once. With `alloc`, use `Rational::mul_add`, `mul_sub`, `checked_mul_div`,
`mul_add_mul`, `mul_sub_mul` and `cmp_products` for exact results or the
context methods to approximate the result.

For `Rational256`, each cross term has magnitude below 2^1022, so
adding two needs at most 1,023 magnitude bits. The denominator needs
at most 1,024. The budget recurrence widens residual comparisons to
2,048 bits. A core-only release probe on x86-64 Linux with Rust 1.101
measured 9,680 bytes of touched thread stack for full-width multiply-add
and multiply-subtract of products, multiply-divide and comparison,
including 6,392 bytes for an empty pthread. This is a sample high-water
mark and can vary across inputs, compilers and targets.

Run `cargo test --locked --test rational_fused` for signed extrema,
cancellation, zero divisors, shared denominators and Python Fraction
vectors. Repeat with `--features alloc` for reference comparisons under
all three rational rounding modes.

## R7 · Reusable reductions

**Proposed after R6.** Extend E1 iterator arithmetic to mergeable exact
sums, products and dot products, starting with `Rational`. Follow
`DecimalBuffer` for reuse. Preserve the previous state on a capacity error.
Test empty identities, shape errors, cancellation, permutations and
partition-independent merging. Compare allocations and timing for owned,
borrowed and reused destinations on the [rational corpus](../../crates/comparison/rational/README.md).
