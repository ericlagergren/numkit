# Exact orthogonal polynomial values

With `alloc`, [`numkit::orthogonal`](../../crates/numkit/src/orthogonal.rs)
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

There is no rounding error in the recurrence. It takes O(n) rational
operations and a constant number of live rational values. Their bit
lengths depend on the inputs and degree. For example Hermite values
can grow factorially. The cap of 10,000 on the degree bounds the number
of steps only. The implementation returns `ConversionError::Range` for
a higher degree and `ConversionError::Invalid` for invalid parameters.

The [tests](../../crates/numkit/tests/orthogonal.rs) check exact low-degree
formulas, Jacobi reflection and endpoints, reduction to Legendre, domain
errors and the degree cap. Independently, [SymPy 1.14](../../tools/orthogonal.py)
constructs the polynomials symbolically before substituting five rational
arguments. Reproduce the 360 [values](../../crates/numkit/tests/orthogonal.txt)
from the repository root.

```sh
python3 tools/orthogonal.py
cargo test --locked --features alloc --test orthogonal
```

## Finite Chebyshev series

[`ChebyshevSeries`](../../crates/numkit/src/orthogonal/series.rs) borrows
the coefficients of f = ∑ cₖ Tₖ in descending degree order. Pass the
output of `RationalPolynomial::to_chebyshev` directly. The constant c₀
has its full weight.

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
|T″ₖ| ≤ k ∑ (k−1−2r)² = k²(k²−1)/3.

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
the space up to `MAX_PRECISION`. The recurrence uses the library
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
cargo test --locked --features alloc --test chebyshev_interval
cargo test --locked --features alloc --lib -- before_mean_value_intersection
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
the degree cap.

```sh
cargo test --locked --features alloc --test chebyshev_series
```
