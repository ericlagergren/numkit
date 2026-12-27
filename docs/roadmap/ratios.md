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

**Proposed after R4.** Distinguish three conversions for binary32 and
binary64. Decode the exact finite value, find the simplest fraction that
round-trips, or round an exact fraction directly to a binary significand.
The first maps both zeros to 0/1 and rejects nonfinite inputs. The second
includes a midpoint only when the target wins that tie. The third should
report rounding direction and exactness.

**Available for simplest round trips.** All five rational types implement
[`from_f32_simplest` and `from_f64_simplest`](../../crates/numkit/src/rational/float.rs).
They minimize the denominator, then the absolute numerator. For example,
`0.1_f64` gives 1/10. Both zeros give 0/1. Bounded conversions are const
and return `ConversionError::Range` if the result does not fit.

The [round-trip tests](../../crates/numkit/tests/rational_float.rs) enumerate
small denominators and compare exact distances to neighboring floats.
They cover powers of two, subnormals, overflow thresholds and both signs.
Use MPFR to verify rounding independently.

## R6 · Fused arithmetic

**Proposed after R2.** Start with an allocation-backed reference for
multiply-add, multiply-subtract, multiply-divide, product comparisons and
sums or differences of products. Cancel before checking the destination.
Apply a `RationalContext` budget once. Bound scratch and carry bits before
specializing to fixed widths. Compare against Python Fraction, including
twice a signed maximum minus that maximum, shared denominators, zero
divisors and cancellation. Measure the widest core-only stack use.

## R7 · Reusable reductions

**Proposed after R6.** Extend E1 iterator arithmetic to mergeable exact
sums, products and dot products, starting with `Rational`. Follow
`DecimalBuffer` for reuse. Preserve the previous state on a capacity error.
Test empty identities, shape errors, cancellation, permutations and
partition-independent merging. Compare allocations and timing for owned,
borrowed and reused destinations on the [rational corpus](../../crates/comparison/rational/README.md).
