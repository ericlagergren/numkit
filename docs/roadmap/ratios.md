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

**Available for directed output.** `to_f32_round` and `to_f64_round`
report how the signed result compares with the exact input. See the
[rounding rules](../../SUPPORT.md#converting-binary-floating-point-values)
and [tests](../../crates/numkit/tests/rational_binary.rs) for both signs,
all ten modes, ties, overflow and subnormal boundaries.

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

**Available with `alloc`.** [RationalSum, RationalProduct and RationalDot](../../crates/numkit/src/rational/big/reductions.rs)
accumulate exact results. Use `push` or `push_owned` for sums and products,
`add_product` or `add_products` for dot products, and `merge` to combine
partitions. Read the result with `value` or consume it with `into_inner`.
Empty sums and dot products give zero. Empty products give one.

`clear` resets to the identity. A first borrowed term can reuse matching
component buffers from the preceding result. Owned first terms transfer
their storage. Subsequent arithmetic can allocate.

`with_max_bits` caps the reduced numerator magnitude and denominator after
each operation. Exceeding the cap returns `Range`. The cap does not bound
scratch memory and an intermediate can exceed it before a later term
would cancel. A batch dot product checks the final result of the batch.
Unequal input lengths return `Invalid`. Both errors leave the receiver
unchanged. Exact results are independent of grouping whenever every
operation succeeds.

The [reduction tests](../../crates/numkit/tests/rational_reductions.rs) cover
permutations, partitions, cancellation, storage transitions and error
recovery. Compare owned, borrowed and reused destinations on independent
pairs from the [rational corpus](../../crates/comparison/rational/README.md).
The probe reports the median of eleven batches per width, including
allocator instrumentation and excluding input preparation.

```sh
cargo test --locked --features alloc --test rational_reductions
python3 crates/comparison/rational/generate.py | \
    cargo run --locked --release --manifest-path tools/noalloc/Cargo.toml \
    --features count --example rational_reductions
```
