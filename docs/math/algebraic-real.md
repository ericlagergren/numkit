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

## Rounding to Decimal

[`to_decimal(&mut cx)`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/decimal.rs)
rounds the selected root using the caller's mode, precision, exponent
limits and clamp setting. Status accumulates in the context, including
conditions selected by its deferred traps. The isolator is unchanged.

```rust
use numkit::{AlgebraicReal, Context, Rational as Q, RationalPolynomial as P, Status};

let p = P::new([1, 0, 0, -2].map(Q::from_integer));
let x = AlgebraicReal::new(p, Q::ZERO..=Q::from_integer(2))?;
let mut cx = Context::new(8)?;
assert_eq!(x.to_decimal(&mut cx).to_string(), "1.2599210");
assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Decimal boundaries

For a nonzero root α, the magnitude and its reciprocal are each at
most 1 + (2⁵¹²−1)² by the [Cauchy bound](rational-isolation.md#searching-the-whole-real-line).
For the reciprocal, remove zero roots before reversing the polynomial.
Each nonzero coefficient magnitude lies between 1/(2⁵¹²−1) and 2⁵¹²−1.
Hence 10⁻³⁰⁹ < |α| < 10³⁰⁹. At most ten exact comparisons with powers
of ten determine the adjusted exponent e.

For precision p through `MAX_DECIMAL_PRECISION` (900), search the grid
k·10^(e−p) for 0 ≤ k < 10^(p+1). On exact equality, convert the signed
rational directly to preserve the preferred exponent and trailing
zero behavior of `Rational::to_decimal`. Otherwise k for the greatest
smaller magnitude has p+1 digits. The last digit is a guard digit
and the remaining fraction is strictly positive and less than one
grid step. The context uses these facts for a single rounding,
including subnormal, carry and overflow cases.

The coefficient search needs at most ⌈(p+1)·log₂(10)⌉ comparisons,
or 2,994 at the limit. Its largest denominator is 10¹²⁰⁹, which
has 4,017 bits. All cuts fit the 4,096-bit component budget. A cut
inside the isolator can require an integer polynomial evaluation
linear in the factor degree, with larger intermediate integers.

### Higher precision and exact contexts

For a larger precision or `Context::UNLIMITED`, clear the original
polynomial's denominators. Its absolute integer leading coefficient D
has at most 512 + 1,024 = 1,536 bits. By the rational root theorem,
α is rational exactly when D·α is an integer. Search the grid k/D
up to the strict upper index ⌊D·10^(e+1)⌋ + 1. This takes at most
2,563 comparisons. A rational root delegates to `Rational::to_decimal`
with the caller's full settings and usual resource limits. In exact
mode a nonterminating rational is invalid.

For an irrational root, a larger finite precision raises
`INSUFFICIENT_STORAGE` and an exact context raises `INVALID_OPERATION`.
Both return a quiet NaN. The [tests](../../crates/numkit/tests/algebraic_decimal.rs)
cover all rounding modes, hidden rationals, exact ties, irrational
neighbors and both precision limits. Run them with
`cargo test --locked -p numkit --features alloc --test algebraic_decimal`.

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
