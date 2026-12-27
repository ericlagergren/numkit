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

## Arithmetic with another real algebraic number

[`checked_add`, `checked_sub`, `checked_mul` and `checked_div`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/arithmetic.rs)
take a second operand and a budget of at most 4,096 bisections.
A successful `Some` result is exact. `Ok(None)` means more than
one distinct candidate remains in the current result interval.
No operation changes its operands. Division by zero returns
`ConversionError::DivisionByZero`.

```rust
use numkit::{AlgebraicReal as A, Rational as Q, RationalPolynomial as P};

let span = Q::ONE..=Q::from_integer(2);
let a = A::new(P::new([1, 0, -2].map(Q::from_integer)), span.clone())?;
let b = A::new(P::new([1, 0, -3].map(Q::from_integer)), span)?;
let sum = a.checked_add(&b, 8)?.unwrap();
let difference = a.checked_sub(&b, 8)?.unwrap();
let product = sum.checked_mul(&difference, 32)?.unwrap();
assert_eq!(product, A::try_from(-Q::ONE)?);
# Ok::<(), numkit::ConversionError>(())
```

The two radicals have several conjugate sums and differences. Both
√2 + √3 and √2 − √3 satisfy t⁴ − 10t² + 1 = 0. The isolating
interval identifies the intended root. A result polynomial need not
be minimal. Repeated roots of a result polynomial are counted once
during isolation, with their multiplicity available on the result.

### Constructing the polynomial

Exact points, zero and linear square-free factors allow rational
arithmetic or a rational affine map. Equal operands have difference
zero and, when nonzero, quotient one. For other quotients, use the
reciprocal transformation first.

For two general operands, make their polynomials p and q monic.
Let m and n be their degrees. At each integer t from zero through
d = mn, compute the [resultant in x](../../crates/numkit/src/polynomial/rational/subresultant.rs)
of p(x) and the second polynomial in this table.

| Operation | Second polynomial | Factors in the resultant for roots α of p and β of q |
| --- | --- | --- |
| Sum | q(t−x) | t−α−β |
| Difference | q(x−t) | α−β−t |
| Product | xⁿq(t/x) | t−αβ |

The product substitution is a polynomial identity. Its coefficients
are those of q in reverse order, multiplied by increasing powers
of t. It requires no division by x. Since p is monic, its resultant
with any polynomial g is the product of g(α) over all its roots with
multiplicity. This remains valid if g loses degree at a sample or
vanishes identically, including t = 0 when q has a zero root.
Thus the resultant in t has degree d and leading coefficient ±1.
Use [exact interpolation](../../crates/numkit/src/polynomial/rational/basis.rs)
and normalize the leading sign.

Before interpolation, require d ≤ 32. A monic output meeting the
coefficient limits has magnitude at each node bounded by
33·32³²·2⁵¹². The common denominator of the samples divides the
common denominator of the coefficients. This gives an early
1,702-bit numerator bound and a 1,024-bit common denominator bound.
Check the actual coefficients again before constructing Sturm chains.

### Selecting the root

Enclose the result by adding the endpoint intervals, subtracting
opposite endpoints or taking the extrema of four products.
A single distinct root in that closed image certifies the result.
Otherwise bisect one operand and recompute the image. Alternate
between operands of positive width. Each bisection uses one step
of the shared budget. The initial image and all later retained
endpoints must respect the 4,096-bit component bound. Exceeding
a size limit returns `ConversionError::Range`, even when a smaller
defining polynomial could describe the same value.

## Integer powers and real roots

[`checked_powi(k, steps)` and `checked_nth_root(n, steps)`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/powers.rs)
use the same exact `Some` and unresolved `None` results as binary
arithmetic. The budget counts input bisections for a power and
output bisections for a root. Excessive budgets or exponent magnitudes
return `ConversionError::Range` even for rational inputs.

```rust
use numkit::{AlgebraicReal as A, Rational as Q, RationalPolynomial as P};

let neg = A::new(
    P::new([1, 0, -2].map(Q::from_integer)),
    Q::from_integer(-2)..=Q::ONE,
)?;
let cube = neg.checked_nth_root(3, 0)?.unwrap();
assert_eq!(cube.checked_powi(3, 0)?, Some(neg));
let reciprocal_square = cube.checked_powi(-2, 4)?.unwrap();
let half = A::try_from(Q::new(1, 2)?)?;
assert_eq!(reciprocal_square.checked_powi(3, 4)?, Some(half));
# Ok::<(), numkit::ConversionError>(())
```

### Raising a root to a power

Zero to zero is one. A negative exponent first takes the reciprocal,
so a zero base gives `ConversionError::DivisionByZero`. For a positive
power k of a general input, use the resultant of monic p(x) and
t−xᵏ. The product of t−αᵏ over all roots α of p has the original
degree. Different roots can produce the same power, which increases
its multiplicity. For example, cubing a root of x³−2 gives a root
of (t−2)³.

First clip the input interval to the sign of the selected root.
The power is monotone on this interval. Compute the two endpoint
powers and order them before counting distinct roots. If several
candidates remain, bisect the input and repeat.

### Selecting a real nth root

Zero degree and even roots of negative numbers give
`ConversionError::Invalid`. An even root is nonnegative. An odd root
has the sign of its input. Recognized rational points with an exact
rational root can be returned directly. Otherwise substitute tⁿ
into p. Check n times the original degree against the degree limit
before constructing the polynomial.

On the chosen side of zero, map the endpoints to integer root
bounds rounded outward. For a nonnegative rational a/b, the integer
floor of its nth root equals the integer nth root of ⌊a/b⌋. For the
ceiling, compare the floor's nth power times b with a to decide
whether to add one. For a negative branch, reflect the bounds and
reverse their order.

The map t ↦ tⁿ increases strictly on the selected branch. Compare
each midpoint's exact nth power with the original number to choose
the next half interval. Both this comparison and powers of input
endpoints use the 4,096-bit component limit. A b-bit integer has
an nth power of at least n(b−1)+1 bits, so some oversize powers
can be rejected before exponentiation.

## Evaluating a rational polynomial

Use [`RationalPolynomial::evaluate_algebraic`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/evaluate.rs)
for a polynomial f at one root α. For example, if α⁶ = 2, the
binary product α(α+1) uses two degree-six inputs and would exceed
the degree limit of 32. Direct evaluation of α² + α + 1 uses the
same α throughout and needs degree six.

```rust
use numkit::{AlgebraicReal, ConversionError, Rational as Q, RationalPolynomial as P};

let n = Q::from_integer;
let p = P::new([1, 0, 0, 0, 0, 0, -2].map(n));
let x = AlgebraicReal::new(p, n(1)..=n(2))?;
let shifted = x.checked_affine(&n(1), &n(1))?;
assert_eq!(x.checked_mul(&shifted, 16), Err(ConversionError::Range));
let f = P::new([1, 1, 1].map(n));
let y = f.evaluate_algebraic(&x, 16)?.unwrap();
let expected = P::new([1, -6, 15, -24, 9, 6, 1].map(n));
assert_eq!(y, AlgebraicReal::new(expected, n(3)..=n(4))?);
# Ok::<(), ConversionError>(())
```

For a monic defining polynomial p of degree d, the resultant in z of
p(z) and t−f(z) equals the product of t−f(β) over all roots β of p,
counting multiplicity. Its degree is d, including when distinct
conjugates have the same image. Recover the polynomial by the same
d+1 exact samples used for arithmetic. Constant polynomials, recognized
rational arguments and affine functions have direct paths.

Enclose the selected value by interval Horner evaluation. At each
step take the extrema of four exact endpoint products before adding
the next coefficient. The enclosure can contain extra candidate
values, including real images of nonreal roots. If so, bisect the
input isolator and recompute the enclosure. Each bisection costs
one step. `Ok(None)` means the budget ran out before the candidate
was unique.

Check the map's degree and coefficients even for a zero argument.
The same limits apply to the result polynomial. Every retained
Horner product and sum, including on the rational path, must fit
the 4,096-bit component bound. A later cancellation cannot undo a
size error. There are at most 32 Horner stages per enclosure and
at most 4,096 bisections. Run the [tests](../../crates/numkit/tests/algebraic_evaluate.rs)
with `cargo test --locked -p numkit --features alloc --test algebraic_evaluate`.

## Limits and checks

| Input or operation | Maximum |
| --- | ---: |
| Defining polynomial degree | 32 |
| Absolute exponent or root degree | 32 |
| Bits of a reduced coefficient numerator or denominator | 512 |
| Bits of the common denominator of all coefficients | 1,024 |
| Bits of a reduced endpoint or comparison component | 4,096 |
| Bisections requested in one call | 4,096 |

The 512-bit limit applies to rational point conversions and both
affine parameters. Limits on the transformed representation can reject
a result even when another polynomial would fit. The limits bound
inputs and stored results. Sturm chains, gcd calculations and changes
of variable can use larger temporary integers.

The [tests](../../crates/numkit/tests/algebraic_real.rs) cover repeated
roots, shared factors outside the overlap, narrow separation, failure
without partial refinement, and integer polynomial checks of 225
rational maps. The [arithmetic tests](../../crates/numkit/tests/algebraic_arithmetic.rs)
also check independent quadratic and cubic polynomials, zero factors,
99 pairs of hidden rational roots and budget failures. The
[power and root tests](../../crates/numkit/tests/algebraic_powers.rs)
cover nested radicals, signed rational inputs, conjugates that
coincide after powering and exact budget boundaries.

```sh
cargo test --locked -p numkit --features alloc --test algebraic_real --test sturm_counts --test rational_isolation --test rational_polynomial
cargo test --locked -p numkit --features alloc --test algebraic_arithmetic --test algebraic_powers --test polynomial_bases
```
