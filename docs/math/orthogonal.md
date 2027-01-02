# Exact orthogonal polynomial values

With `solve`, [`numkit::orthogonal`](../../crates/numkit/src/orthogonal.rs)
evaluates each polynomial at a rational argument x. Negative arguments
and values outside the usual orthogonality interval are valid. For
decimal output convert the final rational with `Rational::to_decimal`
and the destination context.

For degree k ≥ 2 let p and q be the last two values in descending degree.
All families have value 1 at degree zero.

| Function | Degree one | Degree k |
| --- | --- | --- |
| `chebyshev_t` | x | 2xp − q |
| `chebyshev_u` | 2x | 2xp − q |
| `legendre` | x | ((2k−1)xp − (k−1)q)/k |
| `hermite_h` (physicists) | 2x | 2xp − 2(k−1)q |
| `hermite_he` (probabilists) | x | xp − (k−1)q |
| `generalized_laguerre` | 1+α−x | ((2k−1+α−x)p − (k−1+α)q)/k |
| `laguerre` | 1−x | Generalized Laguerre with α = 0 |

For `jacobi` use the weight (1−x)ᵅ(1+x)ᵝ. With s = α+β and u = 2k+s,
start at (α−β+(2+s)x)/2 for degree one. For higher degrees compute

    ((u−1)(u(u−2)x + α²−β²)p − 2(k−1+α)(k−1+β)u q)
    / (2k(k+s)(u−2)).

The parameters α and β must exceed −1, including for degree zero.
This makes all divisors positive from degree two onward. Supplying the
linear term separately avoids a zero denominator when α+β = −1.

All evaluations are exact and keep a constant number of live rationals.
The scalar functions accept the full `u32` degree type. `MAX_DEGREE`
retains the old value of 10,000 for callers that use it to size work.
Limit degrees and input bit lengths from untrusted sources. Even a short
calculation can exhaust memory.

## Rolling recurrences and endpoints

Legendre, Hermite, Laguerre and Jacobi can take O(n) rational operations.
The inclusive index range ends at n without incrementing its final value.
Widening k to `i128` before computing coefficients covers 2k even at
`u32::MAX`. Products involving parameters use arbitrary precision.

Invalid parameters give `ConversionError::Invalid` before any shortcuts.
For B(n, a) = binomial(n+a, n) the endpoint values are

    Lₙ⁽ᵅ⁾(0) = Pₙ(α, β)(1) = B(n, α)
    Pₙ(α, β)(−1) = (−1)ⁿ B(n, β).

These follow from the constant term of the Laguerre expansion and the
Jacobi normalization and reflection. Compute B as the product of (a+k)/k
for k from 1 through n. If a is an integer below n, then 0 ≤ a < n and
we can exchange a and n by symmetry. This takes a steps even at maximum
degree. The numerator a+k is formed as a rational.

Legendre gives (±1)ⁿ at ±1. Odd Legendre, Hermite and symmetric Jacobi
polynomials vanish at zero by parity. At zero the Hermite recurrences
give He₂ₘ(0) = (−1)ᵐ (2m−1)!! and H₂ₘ(0) = 2ᵐ He₂ₘ(0). Each factor
2k−1 ≥ k, so both magnitudes are at least m!. On 32-bit targets return
`ConversionError::Range` if this lower bound exceeds integer storage.
Other large calculations and intermediate allocations can still fail
for lack of memory.

## Chebyshev doubling

For every `u32` degree n, compute both kinds from the pair
(v, u) = (Uₖ₋₁, Uₖ) for the binary prefix k, starting with (0, 1).
Squaring the k-th power of the recurrence matrix with rows (2x, −1)
and (1, 0) gives

    U₂ₖ₋₁ = v(2u − 2xv)
    U₂ₖ   = u² − v²
    U₂ₖ₊₁ = u(2xu − 2v).

A zero bit selects the first two values and a one bit the last two.
The indices are implicit, including the initial −1. Zero and one return
directly. At most 32 steps use bit positions 31 down to 0, including at
`u32::MAX`. The final Tₙ = Uₙ − x Uₙ₋₁ has the required first two
values and recurrence.

Write 2x = p/q in lowest terms. For n ≥ 1, Uₙ and 2Tₙ are monic integer
polynomials of degree n in 2x. Clearing qⁿ gives pⁿ modulo q, so the
denominator of each result is divisible by qⁿ, even after dividing
2Tₙ by two. For x ≥ 1 each recurrence has successive values growing
by a factor of at least x, by induction from degree one. Parity handles
x ≤ −1. Thus each absolute numerator is at least (|p|/2)ⁿ outside
(−1, 1). Inside that interval q > |p|/2 already bounds the larger
component from below.

If the resulting lower bound requires more bits than the integer
representation permits, return `ConversionError::Range`. The bit count
is a `u64`, and on 32-bit targets the integer's vector of 32-bit limbs
is also limited to `isize::MAX` bytes. The bound uses the component's
64-bit word count times 64, then multiplies by the degree. Even a
64-bit count and a 32-bit degree fit this calculation in `u128`. This
is a sufficient check only. Large results and intermediate allocations
can still exhaust memory.

The [tests](../../crates/numkit/tests/orthogonal.rs) check exact low-degree
formulas, Jacobi reflection and endpoints, reduction to Legendre, domain
errors, Chebyshev closed forms and maximum indices. Independently, [SymPy 1.14](../../tools/orthogonal.py)
constructs the polynomials symbolically before substituting five rational
arguments. Reproduce the 360 [values](../../crates/numkit/tests/orthogonal.txt)
from the repository root.

```sh
python3 tools/orthogonal.py
cargo test --locked --features solve --test orthogonal
```

## Finite Chebyshev series

[`ChebyshevSeries`](../../crates/numkit/src/orthogonal/series.rs) borrows
the coefficients of f = ∑ cₖ Tₖ in descending degree order. Pass the
output of `RationalPolynomial::to_chebyshev` directly. The constant c₀
has its full weight.

The constructor checks that the degree, including leading zeros, fits
the `u32` indices used by truncation and minimax witnesses. A larger
degree gives `ConversionError::Range`. The series borrows its slice
without copying. Limit the coefficient count and bit lengths for
untrusted inputs. Evaluation takes linear work in rational operations
and minimax bounds can need O(n log n) operations. Even a constant
number of intermediate rationals can exhaust memory.

For f of degree n start bₙ₊₁ = bₙ₊₂ = 0 and use the same initial values
for their derivatives d. Clenshaw's backward recurrence for k = n down
to 1 gives

    bₖ = cₖ + 2x bₖ₊₁ − bₖ₊₂
    dₖ = 2bₖ₊₁ + 2x dₖ₊₁ − dₖ₊₂.

The results are f = c₀ + x b₁ − b₂ and f′ = b₁ + x d₁ − d₂. This
applies at ±1 and outside the orthogonality interval. Value-only
evaluation omits the derivative recurrence. Both paths take linear
work in rational operations without expanding into powers of x.

### Values and derivatives on intervals and balls

Use [`evaluate_interval_with` or `evaluate_ball_with`](../../crates/numkit/src/orthogonal/series/enclose.rs)
for a finite decimal interval or ball. The corresponding
`evaluate_interval_with_derivative` and `evaluate_ball_with_derivative`
methods return enclosures of both f and f′ throughout the input.

```rust
use numkit::{Context, Decimal as D, Interval, Rational as Q, orthogonal::ChebyshevSeries};

// x² = (T₂ + T₀)/2
let c = [Q::new(1, 2)?, Q::ZERO, Q::new(1, 2)?];
let series = ChebyshevSeries::new(&c)?;
let x = Interval::new(D::new(-5, 1), D::new(5, 1))?;
let mut cx = Context::new(6)?;
let (value, slope) = series.evaluate_interval_with_derivative(&x, &mut cx)?;
assert_eq!(value, Interval::new(D::ZERO, D::new(25, 2))?);
assert_eq!(slope, Interval::new(-D::ONE, D::ONE)?);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Start with U₋₁ = 0 and U₀ = 1. For k ≥ 1 use

    Tₖ = x Uₖ₋₁ − Uₖ₋₂,   T′ₖ = k Uₖ₋₁,   Uₖ = 2x Uₖ₋₁ − Uₖ₋₂.

Enclose each rational coefficient and round each interval operation
outward. Compute Tₖ and Uₖ by fused multiply-add at the corners.
Only when the whole input lies in [−1, 1], intersect the basis
enclosures with |Tₖ| ≤ 1 and |Uₖ₋₁| ≤ k.

Repeated occurrences of x in interval operations can overestimate
the variation. For width w below one inside [−1, 1], evaluate at
the endpoint nearest either −1 or 1 as well. Intersect with the
point enclosures expanded on both sides by the mean-value bounds

    f    radius = w ∑ |cₖ| k²,
    f′   radius = w ∑ |cₖ| k²(k²−1)/3.

For the second bound, Uₖ₋₁ is the sum of T at indices |k−1−2r|
for r = 0,…,k−1. This follows by taking real parts of the geometric
sum for Uₖ₋₁(cos θ). Differentiating and using |T′ⱼ| ≤ j² gives
|T″ₖ| ≤ k ∑ (k−1−2r)² = k²(k²−1)/3. The undivided product fits
`u128` for every `u32` index and the division by three is exact.

For T₆₄ on [0.99999, 1] the basic recurrence reaches both global
caps. The [tests](../../crates/numkit/tests/chebyshev_interval.rs)
check the narrower result at six significant digits. The exact
endpoint change gives a lower bound on the true range width.
The last column rounds that change to six significant digits
for comparison.

| Quantity | Recurrence width | Final width | Endpoint change |
| --- | ---: | ---: | ---: |
| Value | 2 | 0.04096 | 0.0406812 |
| Derivative | 8192 | 55.92 | 55.6821 |

Each pass takes linear work in decimal and rational operations and
a constant number of live intervals. For degree n including padding,
the working precision adds 8 + min(⌈n/2⌉, 64) digits, limited by
the space up to `Context::MAX_PRECISION`. The recurrence uses the library
exponent range. Final bounds round outward with the caller's limits.
Balls use an outward input interval and include midpoint rounding in
the output radius. An empty series gives zero. Constant series skip
the input conversion.

The guard digits can reduce widening. They do not guarantee tight
bounds. Conditions accumulate in the caller without changing its
rounding mode or traps. Overflow or excessive storage gives `Range`.
An exact context rejects nonterminating coefficients with `Invalid`.
Use finite precision for untrusted input scales.

```sh
cargo test --locked --features poly,solve --test chebyshev_interval
cargo test --locked --features poly,solve --lib -- before_mean_value_intersection
```

### Dropping high degrees

On [−1, 1], put x = cos θ. The identity Tₖ(x) = cos(kθ) gives |Tₖ| ≤ 1.
Also T′ₖ(x) = k Uₖ₋₁(x). Since Uₖ₋₁(cos θ) is a sum of k complex
exponentials of unit modulus, its magnitude is at most k, including
the endpoint limits. Thus `truncate(m)` bounds the discarded value by
∑ |cₖ| and the discarded derivative by ∑ k²|cₖ| for k > m. Both bounds
can be sharp at x = 1. They apply only to truncation of the supplied
finite series on [−1, 1]. Any error in approximating an underlying
function requires its own bound.

[Checks](../../crates/numkit/tests/chebyshev_series.rs) compare against
the first- and second-kind recurrences and exact power-basis evaluation.
They include an empty series, nonzero constant, endpoint equality and
truncation above degree 10,000, including a target of `u32::MAX`.

```sh
cargo test --locked --features poly,solve --test chebyshev_series
```

### How close is truncation to the best approximation?

For a finite series f, let Eₘ be the smallest uniform error on
[−1, 1] among **all** real polynomials of degree at most m.
[`minimax_bounds(m)`](../../crates/numkit/src/orthogonal/minimax.rs)
returns a truncation p and exact rational bounds

    lower ≤ Eₘ ≤ max |f(x) − p(x)| ≤ upper.

Equality of the bounds certifies p as minimax. Otherwise the
possible excess error is at most upper − lower. If lower > 0,
the error is at most upper/lower times optimal. An open gap leaves
optimality undecided. The bounds concern values of this finite
series only. The truncation still carries its separate derivative
error bound.

For example, T₂ + T₁ = 2x² + x − 1 has minimum −9/8 at −1/4
and maximum 2 at 1. The best constant is the midpoint 7/16.
Its error 25/16 lies strictly between the returned bounds 1 and 2.
The truncation is zero, with error 2. In contrast, T₁ − T₃ also
returns bounds 1 and 2 for m = 0, and its zero truncation is optimal
by odd symmetry.

```rust
use numkit::{Rational as Q, orthogonal::ChebyshevSeries};

let terms = [Q::ONE, Q::ONE, Q::ZERO];
let bounds = ChebyshevSeries::new(&terms)?.minimax_bounds(0);
assert_eq!(bounds.lower_bound(), &Q::ONE);
assert_eq!(bounds.upper_bound(), &Q::from_integer(2));
assert!(!bounds.certifies_minimax());
assert_eq!(bounds.truncation().series.evaluate(&Q::ONE), Q::ZERO);
# Ok::<(), numkit::ConversionError>(())
```

#### Alternating averages

For each j > m through the series degree n, take the weighted average

    Lⱼ(f) = (1/j) ∑′ (−1)ʳ f(cos(rπ/j)),   r = 0,…,j.

The prime gives the two endpoints half weight. The absolute weights
sum to one, so |Lⱼ(g)| ≤ max |g|. Reflecting the interior samples
extends the sum to r = 0,…,2j−1 with equal absolute weight 1/(2j).
For Tₖ the result is the real part of the average of the geometric
progression with ratio exp(iπ(k+j)/j). This average vanishes unless
k+j is a multiple of 2j, in which case the average is one.

Thus Lⱼ vanishes on every degree-m candidate q. For the supplied f,

    Lⱼ(f − q) = Lⱼ(f) = cⱼ + c₃ⱼ + c₅ⱼ + … .

Take the largest absolute value of these **signed sums**. Its
smallest maximizing j is `witness_degree()`. If any discarded
coefficient is nonzero, the highest such index gives a nonzero
sum by itself. Otherwise both bounds are zero and the witness
is `None`.

When only cₙ is discarded, both bounds equal |cₙ|. To use this
for xⁿ on [a, b], substitute x = (a+b)/2 + ht with h = (b−a)/2.
The coefficient of Tₙ(t) is hⁿ/2ⁿ⁻¹ for n ≥ 1, so that is the best
uniform error of degree n−1. Several terms can also give equality,
for example T₂ + T₆ + T₁₀ with m = 1 and j = 2.

The sums visit at most 1 + n/(2j) coefficients per j. In the worst
case this takes O(n log n) rational operations, with a constant
number of rational temporaries. Bit costs depend on the inputs.
For example, adding terms with coprime denominators can produce
a denominator as large as their product.

The [tests](../../crates/numkit/tests/chebyshev_minimax.rs)
check 332 cuts independently by reducing the series in the power
basis modulo (x²−1)T′ⱼ. The remainder interpolates the values at
all j+1 extrema. Its degree-j coefficient divided by the leading
coefficient of Tⱼ recovers the signed average.

```sh
cargo test --locked --features poly,solve --test chebyshev_minimax
```
