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

## Combining independent radicals

[Convert a `QuadraticSurd` or `Biquadratic`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/surd.rs)
by value or by reference. The following example checks that
√8/2 + √12/2 equals √2 + √3, then adds an independent third radical.

```rust
use numkit::{AlgebraicReal as A, Biquadratic, QuadraticSurd, Rational as Q};

let n = Q::from_integer;
let x = QuadraticSurd::new(n(0), Q::new(1, 2)?, n(8))?;
let y = QuadraticSurd::new(n(0), Q::new(1, 2)?, n(12))?;
let pair = Biquadratic::new([n(2), n(3)], [0, 1, 1, 0].map(n))?;
let sum = A::try_from(&x)?.checked_add(&A::try_from(&y)?, 16)?.unwrap();
assert_eq!(sum, A::try_from(pair)?);
let third = A::try_from(QuadraticSurd::sqrt(n(5))?)?;
let total = sum.checked_add(&third, 32)?.unwrap();
assert_eq!(total.polynomial().degree(), Some(8));
assert_eq!(A::try_from(&x)?.to_quadratic_surd()?, Some(x));
# Ok::<(), numkit::ConversionError>(())
```

For a quadratic expression a ± √q, q includes the square of the
radical coefficient. When q is zero, use the rational point a.
Otherwise the roots of (t−a)²−q lie on opposite sides of a. The
sign selects the interval between a and the corresponding signed
[Cauchy bound](rational-isolation.md#searching-the-whole-real-line).

A biquadratic value has a minimal polynomial of degree one, two or
four. The degree-one case gives a rational point directly. In a
quadratic subfield, sign flips can yield repeated conjugates. Count
distinct roots with Sturm's theorem so duplicates share one location.

Start with the exact rational translation a. Add an interval for
each nonzero radical term. For a magnitude x ≥ 1, set
m = ⌊√⌊x²⌋⌋. Then m ≤ x < m+1, since squaring a nonnegative integer
gives an integer. For x < 1, apply this construction to 1/x and use
[1/(m+1), 1/m]. For a single radical, extend the lower magnitude
bound to zero to retain the rational vertex as one endpoint.
Reverse and negate the bounds for a negative term.
This avoids an initial search across a large rational translation
and keeps the width small even for tiny terms.

If multiple distinct roots remain, compare the value with the rational
midpoint using exact signs in the biquadratic field. Equality collapses the interval to a point. Otherwise keep
the closed half containing the value. The selected root stays in
every interval. Each split halves the width, and the finite set of
other distinct roots has positive distance from the selected one.
Thus a single distinct root remains after finitely many steps.

`Biquadratic::MAX_BITS` remains available for compatibility. There is
no fixed bit limit on generators, terms, polynomial coefficients or
rational cuts. `minimal_polynomial` reserves two, three or five
coefficient slots and returns `Range` if the reservation fails.
This does not bound the integer storage for each coefficient.
Limit component sizes for untrusted inputs. Exact arithmetic can
exhaust memory, and nearly coincident conjugates can require many
bisections.

### Recognizing a quadratic expression

`to_quadratic_surd()` returns an exact `Some` for recognized points,
zero and roots whose selected square-free factor is linear or
quadratic. For ax² + bx + c, compare the root to −b/(2a) to choose
the sign of the square root of (b²−4ac)/(2a)². These operations use the
integer coefficients of the selected factor.

`Ok(None)` leaves the degree of the value undetermined. For example,
(t²−2)(t−5) on [0, 2] selects √2, but its square-free factor has
degree three. This conversion performs no irreducible factorization.
There is no general conversion back to a biquadratic basis.

The [radical tests](../../crates/numkit/tests/algebraic_surds.rs)
cover equivalent bases, cancellation, closely spaced roots and
repeated factors. The [biquadratic tests](../../crates/numkit/tests/biquadratic.rs)
check the selected roots against stored FLINT bounds. Run both with
`cargo test --locked -p numkit --features alloc --test algebraic_surds --test biquadratic`.

## Choosing and refining a root

`new` checks the closed interval with an exact
[Sturm count](rational-isolation.md). The zero polynomial, constants,
reversed intervals and intervals containing zero or several distinct
roots give `ConversionError::Invalid`. An endpoint that is the unique
root becomes both bounds. In particular, recheck any open region from
a root isolation search before treating its endpoints as included.

The constructor accepts arbitrary rational coefficients and common
denominators. Their sizes can dominate the cost of Sturm factorization.
Limit them separately for untrusted inputs.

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

The constructor, refinement and rational comparisons accept arbitrary
rational endpoint sizes. Each midpoint is exact. The denominator can
gain one bit per split after clearing the initial denominators. Even a
large requested budget uses only the current pair of endpoints, but the
work and integer storage can grow substantially. Limit endpoint sizes
and requested steps for untrusted inputs. An irrational root never
collapses to a point, so `refine` will take every requested step.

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

Handle zero directly, including a zero of repeated multiplicity.
For a nonzero root α, compare |α| with one. If smaller, compare it
with 10⁻¹, 10⁻², 10⁻⁴ and so on until a lower bound is known. Otherwise
use 10, 10², 10⁴ and so on until a strict upper bound is known. A finite
positive magnitude eventually falls between consecutive probes.
Bisect the exponent interval to find e with 10ᵉ ≤ |α| < 10ᵉ⁺¹.
All comparisons are exact, including equality at a power of ten.

For any finite context precision p, search the grid
k·10^(e−p) for 0 ≤ k < 10^(p+1). On exact equality, convert the signed
rational directly to preserve the preferred exponent and trailing
zero behavior of `Rational::to_decimal`. Otherwise k for the greatest
smaller magnitude has p+1 digits. The last digit is a guard digit
and the remaining fraction is strictly positive and less than one
grid step. The context uses these facts for a single rounding,
including subnormal, carry and overflow cases.

### Searching a grid

Reflect negative roots and their isolators into positive magnitudes.
For either grid, intersect the strict isolator with [10ᵉ, 10ᵉ⁺¹) before
scaling the endpoints. For a grid step n/d, the scaled index of x is
xd/n. Round the upper index up. Round the lower index down when it
comes from the strict isolator. When clipping at 10ᵉ, choose the
greatest integer strictly below its scaled index, since 10ᵉ can itself
be the root.

The indices strictly enclose the desired value in grid units. Every
intermediate grid point lies inside the original isolator, so the
square-free factor tells which direction to search. Its integer sign
test uses the unreduced grid fraction directly. Only an exact hit
needs reduction to recover the preferred decimal exponent.

The coefficient search needs at most ⌈(p+1)·log₂(10)⌉ comparisons.
Its denominator before reduction is 10^max(0,p−e). Each interior cut
can require an integer polynomial evaluation linear in the factor
degree, with larger intermediate integers. The cost of each comparison
can grow substantially with precision. Limit precision for untrusted
requests. Exponent doubling and e−p use checked `i64` arithmetic.
The absolute power index must fit `usize`. A range failure signals
`INSUFFICIENT_STORAGE`. Large integer operations can exhaust memory.

### Rational shortcuts and exact contexts

Above the historical `MAX_DECIMAL_PRECISION` threshold (900), check
for rational roots first. A short terminating result then needs no
precision-sized grid. For this check and `Context::UNLIMITED`, use
the square-free factor retained at construction. It has integer
coefficients. Let D be the magnitude of its leading coefficient.
By the rational root theorem, α is rational exactly when D·α is
an integer. Search the grid k/D up to the strict upper index
⌈D·10^(e+1)⌉. A rational root delegates to `Rational::to_decimal`
with the caller's full settings and usual resource limits. In exact
mode a nonterminating rational is invalid.

For an irrational root, an exact context raises `INVALID_OPERATION`
and returns a quiet NaN. Finite contexts continue with the decimal
grid at the requested precision. The [tests](../../crates/numkit/tests/algebraic_decimal.rs)
cover all rounding modes, hidden rationals, exact ties, irrational
neighbors, subnormal rounding and directed cuts through 1,250 digits. Run them with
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

## Arithmetic with another real algebraic number

[`checked_add`, `checked_sub`, `checked_mul` and `checked_div`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/arithmetic.rs)
take a second operand and the caller's bisection budget.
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

Check the degree product and d+1 for overflow and reserve d+1 nodes
and values before sampling. Keep each sample as an exact rational.
Its denominator divides the common denominator of the coefficients,
but the numerator can grow substantially at larger nodes. For a
degree-d output with coefficients of absolute value at most M,
the value at each integer node from 0 through d is bounded in
magnitude by (d+1)·max(1,d)ᵈ·M. Neither the samples nor the recovered
coefficients have a fixed bit limit.

### Selecting the root

Enclose the result by adding the endpoint intervals, subtracting
opposite endpoints or taking the extrema of four products.
A single distinct root in that closed image certifies the result.
Otherwise bisect one operand and recompute the image. Alternate
between operands of positive width. Each bisection uses one step
of the shared budget. Wide bounds can make image calculations and
root counts expensive. A degree product or interpolation buffer that
does not fit can still cause `ConversionError::Range`.

## Complex algebraic numbers

Use [`Complex<AlgebraicReal>`](../../crates/numkit/src/pairs/algebraic.rs)
when the real and imaginary components are known separately.
Each component has its own polynomial and real isolator. Equality
compares both values exactly, even across different defining
polynomials. Construction does not require a common number field.

```rust
use numkit::{AlgebraicReal as A, Complex, Rational as Q, RationalPolynomial as P};

let n = Q::from_integer;
let x = A::new(P::new([1, 0, -2].map(n)), n(1)..=n(2))?;
let y = A::new(P::new([1, 0, -3].map(n)), n(1)..=n(2))?;
let z = Complex::new(x.clone(), y.clone());
let w = Complex::new(y, x);
let value = z.try_div(&w, 32)?.unwrap();
// (√2 + i√3)/(√3 + i√2) = (2√6 + i)/5.
let real = A::new(P::new([25, 0, -24].map(n)), n(0)..=n(1))?;
assert_eq!(value, Complex::new(real, A::try_from(Q::new(1, 5)?)?));
# Ok::<(), numkit::ConversionError>(())
```

The step limit applies to **each** scalar isolation. For a limit
of s the maximum number of bisections is as follows.

| Method | Calculation for z = a + ib and w = c + id | Bisections |
| --- | --- | --- |
| `try_conj()` | a − ib | 0 |
| `try_add(w, s)`, `try_sub(w, s)` | Component sums or differences | 2s |
| `try_norm_sqr(s)` | a² + b² | 3s |
| `try_mul(w, s)` | (ac − bd) + i(ad + bc) | 6s |
| `try_div(w, s)` | ((ac + bd) + i(bc − ad))/(c² + d²) | 11s |

The product of conjugates uses the squared modulus. For a square,
double the single product ab to compute the imaginary part.
Dividing by a real or purely imaginary value skips the squared
modulus. Check the divisor's components against zero exactly,
even when both isolators contain zero. A zero divisor gives
`DivisionByZero`, including for zero divided by zero.

The first unresolved isolation gives `Ok(None)`. Neither input
changes. The scalar storage checks apply to every intermediate,
so degree growth can cause `Range` even for a simple result.
The representation requires two real algebraic inputs. It does
not isolate complex roots from a polynomial and a region.
Run the [tests](../../crates/numkit/tests/algebraic_complex.rs)
with `cargo test --locked -p numkit --features alloc --test algebraic_complex`.

### Independent complex projections

The [generator](../../tools/algebraic_complex_cuts.py) computes each
operation in FLINT's complex `qqbar` field before taking the real and
imaginary parts. The [Rust test](../../crates/numkit/tests/algebraic_complex_cuts.rs)
instead starts from two independently isolated real roots per operand.
This checks arithmetic on complex pairs. It does not exercise a solver
for arbitrary complex algebraic roots.

Cases include four distinct quadratic fields, a cubic paired with a
quadratic, a divisor with irrational squared modulus, both axis
divisions, equal values from different polynomials, conjugates and
exact cancellation. For the principal roots of 1 ± i, the real and
imaginary components satisfy 4x⁴−4x²−1 = 0 and 4y⁴+4y²−1 = 0.
The test selects the positive real root and the corresponding signed
imaginary root. It also checks the principal cube root of −1.

Each [row](../../crates/numkit/tests/algebraic_complex_cuts.txt)
contains the operation, two operand names and two component witnesses.
A dash marks an unused operand or component. A fraction requires
exact equality. An integer k gives the strict bounds k/10⁸⁰ and
(k+1)/10⁸⁰. The 53 complex results and six squared norms give
35 exact comparisons and 77 strict intervals. These checks use
the committed file without external libraries.

```sh
cargo test --locked -p numkit --features alloc --test algebraic_complex_cuts
```

To regenerate with python-flint 0.9.0 and FLINT 3.6.0, run from
the repository root.

```sh
python3 -m venv /tmp/numkit-projections
/tmp/numkit-projections/bin/python -m pip install python-flint==0.9.0
/tmp/numkit-projections/bin/python tools/algebraic_complex_cuts.py > /tmp/numkit-projections/cuts.txt
cmp crates/numkit/tests/algebraic_complex_cuts.txt /tmp/numkit-projections/cuts.txt
```

## Integer powers and real roots

[`checked_powi(k, steps)` and `checked_nth_root(n, steps)`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/powers.rs)
use the same exact `Some` and unresolved `None` results as binary
arithmetic. The budget counts input bisections for a power and
output bisections for a root. Exponents use the full `i32` range and
root degrees are positive `u32` values. Bound them for untrusted
inputs. A small step count does not limit polynomial or integer size.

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
so a zero base gives `ConversionError::DivisionByZero`. Keep its
magnitude unsigned to include `i32::MIN`. Recognize zero and ±1 by
exact comparison even if a higher-degree polynomial hides the value.

For a positive power k of a general input, use the resultant of monic p(x) and
t−xᵏ. The product of t−αᵏ over all roots α of p has the original
degree. Different roots can produce the same power, which increases
its multiplicity. For example, cubing a root of x³−2 gives a root
of (t−2)³.

If k is smaller than the degree d of p, construct the monomial directly.
Otherwise use repeated squaring with exact polynomial remainders to
compute r(x) = xᵏ mod p(x). Because p divides xᵏ−r(x), every root α
of p satisfies r(α) = αᵏ. Replacing xᵏ by r in the resultant preserves
every factor, including its multiplicity. This uses O(log k)
polynomial products of degree at most 2d−2 before reduction.
The coefficient bit lengths can still grow linearly in k.

First clip the input interval to the sign of the selected root.
The power is monotone on this interval. Compute the two endpoint
powers and order them before counting distinct roots. If several
candidates remain, bisect the input and repeat.

### Selecting a real nth root

Zero degree and even roots of negative numbers give
`ConversionError::Invalid`. An even root is nonnegative. An odd root
has the sign of its input. Recognized rational points with an exact
rational root can be returned directly. Otherwise substitute tⁿ
into p. For degree m check the product mn and length mn+1 before
reserving the output buffer. Place successive input coefficients
n slots apart and fill the gaps with zeros.

On the chosen side of zero, map the endpoints to integer root
bounds rounded outward. For a nonnegative rational a/b, the integer
floor of its nth root equals the integer nth root of ⌊a/b⌋. For the
ceiling, compare the floor's nth power times b with a to decide
whether to add one. For a negative branch, reflect the bounds and
reverse their order.

The map t ↦ tⁿ increases strictly on the selected branch. Compare
each midpoint's exact nth power with the original number to choose
the next half interval. Compute powers of the rational numerator
and denominator separately. A b-bit integer raised to the nth
power can need up to nb bits. For nonzero components, reject powers
whose lower bound (b−1)n+1 already exceeds the integer capacity.
Neither this check nor the reservation for the dense substitution
guarantees sufficient memory for the operation.

## Evaluating a rational polynomial

Use [`RationalPolynomial::evaluate_algebraic`](../../crates/numkit/src/polynomial/rational/sturm/algebraic/evaluate.rs)
for a polynomial f at one root α. For example, if α⁶ = 2, the
binary product α(α+1) uses two degree-six inputs and interpolates
a degree-36 polynomial. Direct evaluation of α² + α + 1 uses the
same α throughout and needs degree six.

```rust
use numkit::{AlgebraicReal, ConversionError, Rational as Q, RationalPolynomial as P};

let n = Q::from_integer;
let p = P::new([1, 0, 0, 0, 0, 0, -2].map(n));
let x = AlgebraicReal::new(p, n(1)..=n(2))?;
let shifted = x.checked_affine(&n(1), &n(1))?;
let product = x.checked_mul(&shifted, 32)?.unwrap();
assert_eq!(product.polynomial().degree(), Some(36));
let f = P::new([1, 1, 1].map(n));
let y = f.evaluate_algebraic(&x, 16)?.unwrap();
let expected = P::new([1, -6, 15, -24, 9, 6, 1].map(n));
assert_eq!(y, AlgebraicReal::new(expected, n(3)..=n(4))?);
assert_eq!(y, product.checked_affine(&Q::ONE, &Q::ONE)?);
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

Exact Horner products and sums can have much larger rational
components than the final value. There is
one Horner stage per degree per enclosure and
at most `steps` bisections. Run the [tests](../../crates/numkit/tests/algebraic_evaluate.rs)
with `cargo test --locked -p numkit --features alloc --test algebraic_evaluate`.

## Limits and checks

The historical constants `MAX_DEGREE`, `MAX_COEFFICIENT_BITS`,
`MAX_DENOMINATOR_BITS`, `MAX_ENDPOINT_BITS`, `MAX_POWER` and `MAX_STEPS`
remain available for compatibility. They impose no limits on algebraic
arithmetic. A caller can request up to `u32::MAX` bisections per scalar
operation.

A degree product or coefficient count that overflows `usize` gives
`Range`, as does failure to reserve the interpolation or expanded
substitution buffers. Other polynomial and integer allocations can
still exhaust memory. Limit degrees, component bit lengths and work
for untrusted inputs. These bounds matter even with a short bisection
budget. For example, a resultant uses all its interpolation samples
before isolation begins. Sturm chains can use quadratically many
coefficients, and clearing unrelated denominators can produce integers
whose bit length approaches the sum of the input bit lengths.

The [tests](../../crates/numkit/tests/algebraic_real.rs) cover repeated
roots, shared factors outside the overlap, narrow separation, wide
isolators, separation after 4,097 splits and integer polynomial checks of 225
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

## Independent algebraic comparisons

The [reference data](../../crates/numkit/tests/algebraic_cuts.txt)
contains 66 strict rational intervals. In each row `op d e p k` the
selected value lies strictly between k/10ᵖ and (k+1)/10ᵖ. The [Python
generator](../../tools/algebraic_cuts.py) takes the floor in FLINT's
real `qqbar` field and checks both inequalities. For complex products
and quotients it first computes the result in complex `qqbar` and
then extracts each component. The [C++ verifier](../../tools/algebraic_cuts.cpp)
independently isolates the positive roots of integer polynomials in
CGAL/CORE and verifies both strict inequalities by exact comparisons.

The rows cover the positive dth root of 2 for every d from 2 through
32, positive and negative integer powers, the polynomial x²+x−1,
a quadratic surd and a sum of independent square roots. For x = 2^(1/d)
and y = 3^(1/e), the degree pairs (2,3), (3,5) and (4,8) exercise all
four real arithmetic operations. The complex rows check both components
of the product and quotient of x+iy by 2−3i.

The [Rust tests](../../crates/numkit/tests/algebraic_cuts.rs) first
compare the algebraic result with each endpoint. The downward and
upward binary32, binary64 and 34-digit decimal results must be adjacent
and contain the entire interval between them. The interval must lie on
one side of their midpoint, which determines the nearest result. The
tests also check binary rounding directions and decimal exponents and
flags. These intervals certify the selected rounding decisions and
bound the differences between the algebraic values.

For the square root and the 32nd root of 2 the reference intervals
have 920 decimal places. Both roots also exercise 900 significant
digits in all three modes, bringing the total to 600 rounding checks.
To keep this test practical, the degree-32 case starts its 900-digit
search with the interval truncated to 895 decimal places. This leaves
10,000 candidate cells. The comparison against the full reference
interval and the lower-precision rounding tests start with the broad
root returned by `checked_nth_root`.

The Rust tests read the checked-in file with no external libraries.

```sh
cargo test --locked -p numkit --features alloc --test algebraic_cuts
```

To regenerate and independently verify the intervals, install CGAL
with CORE, Boost, GMP and MPFR development headers. The comparison
used CGAL 6.0.1, Python 3.12 and python-flint 0.9.0 with FLINT 3.6.0.
Run from the repository root.

```sh
python3 -m venv /tmp/numkit-algebraic
/tmp/numkit-algebraic/bin/python -m pip install python-flint==0.9.0
data=crates/numkit/tests/algebraic_cuts.txt
/tmp/numkit-algebraic/bin/python tools/algebraic_cuts.py > /tmp/numkit-algebraic/cuts.txt
cmp "$data" /tmp/numkit-algebraic/cuts.txt
c++ -std=c++20 -O1 tools/algebraic_cuts.cpp -lgmp -lmpfr -o /tmp/numkit-algebraic/check
/tmp/numkit-algebraic/check < "$data"
```
