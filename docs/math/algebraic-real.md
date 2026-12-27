# Exact real algebraic numbers

With `alloc`, [`AlgebraicReal`](../../crates/numkit/src/polynomial/rational/sturm/algebraic.rs)
stores a rational polynomial and a closed rational interval that
contains exactly one distinct real root. The polynomial can have
repeated factors and roots outside that interval. A rational number
also converts directly with `AlgebraicReal::try_from`.

```rust
use core::cmp::Ordering;
use numkit::{AlgebraicReal, Rational as Q, RationalPolynomial as P};

let f = P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]);
let g = P::new([Q::ONE, Q::ZERO, Q::from_integer(-3)]);
let interval = Q::ONE..=Q::from_integer(2);
let x = AlgebraicReal::new(&f * &f, interval.clone())?;
let y = AlgebraicReal::new(g, interval)?;
assert_eq!(x.multiplicity(), 2);
assert_eq!(x.try_cmp(&y, 0)?, None);
assert_eq!(x.try_cmp(&y, 1)?, Some(Ordering::Less));

let inverse = x.checked_recip()?;
let twice = inverse.checked_affine(&Q::from_integer(2), &Q::ZERO)?;
assert_eq!(twice, x);
# Ok::<(), numkit::ConversionError>(())
```

## Choosing and refining a root

`new` checks the closed interval with an exact
[Sturm count](rational-isolation.md). The zero polynomial, constants,
reversed intervals and intervals containing zero or several distinct
roots give `ConversionError::Invalid`. An endpoint that is the unique
root becomes both bounds. In particular, recheck any open region from
a root isolation search before treating its endpoints as included.

The count identifies the multiplicity of the selected root. Retain
the corresponding square-free integer factor from the Sturm chain.
It has a single simple root on this interval, so its sign changes at
the root even when the original polynomial has an even multiplicity.
`try_cmp_rational` locates a rational cut relative to the root by
evaluating this factor with integer arithmetic inside the interval.
A cut outside the interval needs only endpoint comparisons.

`refine(steps)` halves the width on each step and collapses to a
point if it encounters an exact root. A failed refinement leaves the
original bounds unchanged. An interval of positive width can still
represent a rational number.

## Equality and bounded ordering

The overlap of two isolators is the only place where their roots
can coincide. Check the relative positions at the ends of the overlap
first. If both roots are strictly inside, a real root of the polynomial
gcd in the overlap belongs to both polynomials. Each polynomial has
only one root there, so this proves equality. A shared factor with
roots elsewhere cannot cause a false match.

`==` uses this exact test, independent of the bounds' widths and the
choice of defining polynomial. For ordering, `x.try_cmp(&y, steps)`
bisects the overlap when needed. Comparing each root against the same
rational cut either proves the order or tells which half contains both.

| Result | Meaning |
| --- | --- |
| `Ok(Some(order))` | Proven order, including equality |
| `Ok(None)` | Proven inequality, with the order unresolved after the requested steps |
| `Err(ConversionError::Range)` | Excessive step budget or midpoint size |

Neither comparison changes either operand. To resolve a close pair,
increase the step budget or refine the operands first. There is no
`Ord` implementation.

## Direct binary conversion

[The binary conversions](../../crates/numkit/src/polynomial/rational/sturm/algebraic/binary.rs)
use the same conventions as `Rational`. They compare the selected root
with exact rational boundaries in the destination format. There is no
refinement budget or intermediate floating-point approximation.

| Destination | Nearest with ties to even | Explicit rounding mode |
| --- | --- | --- |
| binary16 or bfloat16 | `to_half_bits(format)` | `to_half_bits_round(format, mode)` |
| binary32 | `to_f32()` | `to_f32_round(mode)` |
| binary64 | `to_f64()` | `to_f64_round(mode)` |

The nearest methods return `Conversion`, distinguishing exact from
inexact results. The directed methods return the rounded value and
its ordering relative to the exact input. An exact zero gives +0.
A nonzero root rounding to zero retains its sign. `ZeroFiveUp`
produces an odd low significand bit for an inexact conversion.

```rust
use core::cmp::Ordering;
use numkit::{AlgebraicReal, Rational as Q, RationalPolynomial as P, Rounding};

let p = P::new([1, 0, 0, -2].map(Q::from_integer));
let x = AlgebraicReal::new(p, Q::ONE..=Q::from_integer(2))?;
let (lower, a) = x.to_f32_round(Rounding::Floor);
let (upper, b) = x.to_f32_round(Rounding::Ceiling);
assert_eq!((a, b), (Ordering::Less, Ordering::Greater));
assert_eq!(lower.next_up(), upper);
# Ok::<(), numkit::ConversionError>(())
```

The [search](../../crates/numkit/src/binary/search.rs) first determines
the sign, then bisects the unsigned bit patterns from zero to infinity.
At most 63 finite nonzero candidates are needed for binary64. Equality
at a candidate proves exactness. Otherwise compare the magnitude with
the midpoint above the greatest smaller magnitude. For a finite lower
value m·2ᵉ with spacing 2ᵉ, that midpoint is (2m+1)·2ᵉ⁻¹. This also
covers subnormals and the overflow threshold, half a final spacing
above the largest finite result. Even the denominator at half the
least binary64 subnormal fits in 1,076 bits.

[Tests](../../crates/numkit/tests/algebraic_binary.rs) include irrational
roots on opposite sides of a midpoint, rational roots hidden inside
cubics, and both signs at the limits of each format. Run them with
`cargo test --locked -p numkit --features alloc --test algebraic_binary`.
The library tests in `binary::search` also check every nonnegative
finite 16-bit encoding and its upper midpoint in both layouts.

## Rational transformations

`checked_affine(a, b)` maps x to y = a·x + b. For nonzero a the new
polynomial is p((y−b)/a). The endpoints swap order when a is negative.
When a is zero the result is a point with defining polynomial y−b.

`checked_recip()` reverses the coefficients of p to form yⁿp(1/y).
Any zero constant terms turn into leading zeros and are removed.
The represented root's sign determines which side of the pole to keep.
If the old bounds contain zero, the open zero limit is replaced after
inversion by the [Cauchy radius](rational-isolation.md#searching-the-whole-real-line)
of the reversed polynomial, with the appropriate sign. A zero root
gives `ConversionError::DivisionByZero`. Both transformations check
the new polynomial and isolator again.

## Limits and checks

| Input or operation | Maximum |
| --- | ---: |
| Defining polynomial degree | 32 |
| Bits of a reduced coefficient numerator or denominator | 512 |
| Bits of the common denominator of all coefficients | 1,024 |
| Bits of a reduced endpoint or comparison component | 4,096 |
| Bisections requested in one call | 4,096 |

The 512-bit limit applies to rational point conversions and both
affine parameters. Limits on the transformed representation can reject
a result even when another polynomial would fit. The limits bound
inputs and stored results. Sturm chains, gcd calculations and changes
of variable can use larger temporary integers. This API covers real
roots, rational affine maps and reciprocals.

The [tests](../../crates/numkit/tests/algebraic_real.rs) cover repeated
roots, shared factors outside the overlap, narrow separation, failure
without partial refinement, and integer polynomial checks of 225
rational maps. To reproduce the focused checks, run

```sh
cargo test --locked -p numkit --features alloc --test algebraic_real --test sturm_counts --test rational_isolation --test rational_polynomial
```
