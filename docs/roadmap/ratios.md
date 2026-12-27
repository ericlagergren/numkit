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

**Proposed.** Reconstruct a fraction from a signed first term and positive
continued-fraction tail. Reject empty or invalid input and offer a term
limit for untrusted iterators. Extend denominator caps to `BigUint` and
allow open endpoints in `simplest_between`. Check signed round trips,
alternative final-one expansions, caps over 64 bits and full unsigned
denominators. Enumerate small ranges to validate minimality and ties.

## R5 · Binary floating point

**Proposed after R4.** Distinguish three conversions for binary32 and
binary64. Decode the exact finite value, find the simplest fraction that
round-trips, or round an exact fraction directly to a binary significand.
The first maps both zeros to 0/1 and rejects nonfinite inputs. The second
includes a midpoint only when the target wins that tie. The third should
report rounding direction and exactness.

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
