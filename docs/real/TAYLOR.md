# Taylor models of one measurement

Seed a variable with `RealSet::taylor(order, precision)`. A `BinarySet`
produces a `TaylorModel<binary::Float>` with precision in bits. A
`DecimalSet` produces a `TaylorModel<Decimal>` with precision in decimal
digits. Coefficients, remainders and integrals use the same radix.
The result
is empty for an empty input. Use the same seed for every occurrence
of the variable. An independently created seed denotes a different
measurement, even when its endpoints match. Addition, subtraction and
multiplication across seeds return `RealError::Domain`.

For x in [0, 1], multiplying intervals for x and 1 − x gives [0, 1].
At order two the model uses h = x − 1/2 and the polynomial 1/4 − h².
It encloses the range in [0, 1/4] with zero remainder. Restriction to
[0.4, 0.6] yields [0.24, 0.25]. Restricting a model narrows the
polynomial range while retaining the full remainder.

## Certify a one-dimensional minimum

[`global::minimize_taylor`](../../crates/numkit/src/real/taylor/minimum.rs) uses local models for
the box and point callbacks of the [global search](GLOBAL.md). Supply
one function that rebuilds the same objective on every seed. A returned
model must share the supplied axis. The seed encloses the exact requested
subinterval and may be wider. This also applies to point probes with
more significant digits than the working precision. The callback must
be valid over the entire seed. Only points inside the original search
interval can serve as witnesses.

For each box X and model center c, let H enclose X − c. The polynomial
P in h = x − c has interval coefficients, and R is the uniform additive
remainder. In addition to the direct power range on X, enclose P on H by
turning each coefficient into a covering ball and using the
[Bernstein control hull](../../crates/numkit/src/real/sets/polynomial.rs) with one bisection
permitted. For every x in X the retained polynomial value belongs to
this hull because the same h occurs in all powers and the Bernstein
basis weights are nonnegative and sum to one. Add the entire signed
R to that hull before intersecting with the direct model range.
Singleton probes and already exact ranges need only the direct bound.
No derivative of the discarded terms is assumed.

Two [regressions](../../crates/numkit/tests/real/global_taylor.rs) for x² − x illustrate different
sources of improvement.

* On [1,3], interval arithmetic gives [−2,8]. At order two the direct
  range of 2 + 3h + h² is [−1,6]. The Bernstein controls 0, 1, 6 give
  the sharp lower bound. The probe at 1 proves an exact minimum of 0.
* On [0,1] at order one the model is −1/4 + R where R = [0,1/4].
  Restricting this model to 1/2 still gives [−1/4,0]. A fresh point
  model gives an exact value of −1/4 and closes the objective gap.

Use positive order d with 2d representable in `i32` and representable
working precision up to `Context::MAX_PRECISION`. A search with s
completed splits uses 1 + 2s box models and at most 3 + 2s point models.
The point count at the split budget must fit in `usize`. Each extra
Bernstein check needs at most d(d+1) interior control combinations.
Model construction and arithmetic limits can dominate the cost. Check the
returned objective gap and stop reason.

## Integrate a subinterval

For the weight 1/√(x(1−x)) over the unit interval, use
[arcsine-weighted tanh-sinh integration](ARCSINE.md).

Use `integral()` for the full outward-rounded seed domain,
`integral_on(&interval)` for a closed subinterval or
`integral_between(&a, &b)` for exact endpoints in either order.
Both endpoints must be finite and inside the domain, even when equal.
Reversing the limits negates the result. The original remainder applies
throughout the subinterval and its contribution scales with the signed
width. For x² modeled at order one on [−1, 1] the remainder is [0, 1].
Integration from 1/2 to 0 gives [−1/2, 0].

For endpoints a and b let u = a − c and v = b − c with c the original
model center. Compute the signed width b − a before translation. The
integral of each centered power is that width times its average

    (uᵏ + uᵏ⁻¹ v + … + vᵏ)/(k + 1).

This [paired recurrence](../../crates/numkit/src/real/polynomial/integral.rs) avoids the subtraction
of nearly equal rounded antiderivative values. It factors odd moments
through u + v. In decimal, accumulate a + b − c − c before rounding so
nearly opposite displacements preserve cancellation. If the exact
accumulator cannot span the exponents, use the interval sum of the
displacements. Binary models use directed interval sums. Either interval
calculation can give a wider result. Stop at the last
nonzero coefficient and round the final enclosure at the seed precision.
Intermediate calculations use 24 extra digits. Arithmetic limits,
including unrepresentable intermediate powers, can still give errors.

The [subinterval tests](../../crates/numkit/tests/real/taylor_integrals.rs) cover every retained
power with integer antiderivatives, both orientations, close and nearly
opposite endpoints, signed remainders and the Arb exponential primitive.

```sh
cargo test --locked --features real,solve --test real -- taylor_integrals:: model_integral::
```

### Compare panel widths on a Gaussian integral

Run the [example](../../crates/numkit/examples/taylor_gaussian/main.rs) from the repository root.

```sh
cargo run --locked --features real --example taylor_gaussian
```

The [calculation](../../crates/numkit/examples/taylor_gaussian/panels.rs) encloses the integral
of exp(−x²) from 0 to 1 with order 16 and 32 significant digits. It prints
each enclosure and its width. All panel endpoints are exact multiples of
1/8. Accumulate the panel integrals with outward interval addition.

| Method | Width w checked by the regression |
| --- | --- |
| One global model | 10⁻¹¹ < w < 10⁻¹⁰ |
| Same model restricted to eight panels | 10⁻¹¹ < w < 10⁻¹⁰ |
| Eight locally seeded models | 0 < w < 10⁻²⁴ |

A restricted integral scales the original error by each panel width.
Across all eight panels the widths sum to one, so the global remainder
contributes its original uncertainty again. Seeding each panel separately
reduces the maximum displacement from 1/2 to 1/16. This gives a new
remainder for each panel at the cost of eight model constructions.
The final row printed by the example reverses the local limits.

The [regression](../../crates/numkit/tests/real/taylor_gaussian_integral.rs) checks all three
forward enclosures against a separate rational reference. Expanding the
integrand and integrating each monomial gives an alternating sum with
terms (−1)ᵏ/(k! (2k + 1)). On [0, 1] the next exponential term bounds
the pointwise truncation error with its sign. Partial sums through
k = 49 and k = 48 therefore bracket the integral from below and above.
The test also checks that reversing the limits negates the local enclosure.

```sh
cargo test --locked --features real,solve --test real taylor_gaussian_integral::
```

## Enclosure argument

### Inverse hyperbolic functions

Use [`atanh()`, `asinh()` and `acosh()`](../../crates/numkit/src/real/taylor/inverse_hyperbolic.rs)
on one seed. The full input range, including the signed remainder, must
lie inside (−1, 1) for atanh, or at or above 1 for acosh. A disjoint
range gives `RealError::Domain`. A partial overlap gives
`RealError::Unresolved`. If the acosh range starts at 1, its derivative
is singular. Return a zero polynomial and keep the full image in its
remainder. Asinh accepts every finite real argument.

For the point value use odd symmetry where applicable. At nonnegative
x evaluate atanh by its odd series through x = 1/2 and the difference
of the directed logarithms of 1 + x and 1 − x divided by two beyond it.
For asinh through x = 1 use twice atanh of x/(1 + √(1+x²)). For acosh
through x = 3/2 use twice atanh of √((x−1)/(x+1)). Both reduced
arguments lie in [0, 1/2]. Intersect rounding excess with this proved
range before the series evaluation. For larger asinh and acosh
arguments, use ln(x) + ln(1 + √(1 ± 1/x²)), respectively.

Let a be the expansion point inside the full range of Y. Fix
s = max(1, |a|) and d = (Y − a)/s. For any point x in that range
write bₖ for the coefficient of tᵏ in the derivative of f(x+s t)
with respect to t. Start with b₋₁ = 0. For atanh, s = 1 and
G = (1−x)(1+x). Comparing coefficients after multiplying the derivative
by 1−(x+t)² gives b₀ = 1/G and

    G bₖ = 2x bₖ₋₁ + bₖ₋₂.

For asinh use G = (x/s)² + (1/s)². For acosh use
G = ((x−1)/s)((x+1)/s). The derivative is
g(t) = (G + 2(x/s)t + t²)⁻¹ᐟ². Differentiating gives
(G + 2(x/s)t + t²)g′ = −(x/s+t)g. Thus b₀ = 1/√G and

    k G bₖ = −(2k−1)(x/s)bₖ₋₁ − (k−1)bₖ₋₂.

The degree k coefficient of f(x+s t) is bₖ₋₁/k. At x = a substitute
the full displacement model d by Horner evaluation, keeping all
product errors. Repeat the same interval recurrence over the full
input range with the same fixed s to enclose the first omitted
coefficient at the Lagrange point. Multiply by the corresponding
power of the full d range and add to the remainder. Wide domains or
small gaps to a singularity can give large bounds or arithmetic errors.

The [tests](../../crates/numkit/tests/real/taylor_inverse_hyperbolic.rs) use exact rational
bounds on ln(2), ln(3) and ln(5/4). They include nonlinear inputs,
magnitudes 10⁻⁹⁰ and 10⁸⁰⁰, points close to 1 and singular endpoints.

```sh
cargo test --locked --features real,solve --test real taylor_inverse_hyperbolic::
```

### Common model contract

Write a model as P(h) + R for h = x − c. The center c is a rounded
midpoint inside the outward-rounded seed interval. P is a polynomial
of degree at most n with interval coefficients. R is one interval
valid on the whole domain. There is one choice of real coefficients
inside their intervals that works for every x in the domain. With
these coefficients fixed, the true value differs from P(h) by an
integrable error r(x) in R. Only the error may vary with x. All
arithmetic on bounds uses outward rounding.

### Principal arcsine and arccosine

Use [`asin_acos()`](../../crates/numkit/src/real/taylor/inverse_circular.rs) for the pair in
radians, or `asin()` and `acos()` separately. Check the full input
range, including the remainder. A range disjoint from [−1, 1] gives
`RealError::Domain`. A partial overlap gives `RealError::Unresolved`.
At a valid range touching either endpoint the derivative is singular.
Enclose the full angle range as the remainder of a zero polynomial.
This fallback loses dependence on the input, even on subintervals.

On a strict interior range choose an expansion point a inside it.
Both [angle kernels](../../crates/numkit/src/real/series/inverse.rs) evaluate their own constants,
so a small positive arccosine near 1 keeps its relative accuracy.
For g(x) = 1/√(1−x²), write bₖ(a) = g⁽ᵏ⁾(a)/k!. Comparing powers
in (1−x²)g′(x) = x g(x) about a yields b₀ = g(a), b₋₁ = 0 and

    k (1−a²) bₖ = (2k−1) a bₖ₋₁ + (k−1) bₖ₋₂.

Use (1−a)(1+a) to preserve the gap near ±1. The arcsine coefficient
of degree k ≥ 1 is bₖ₋₁/k. Negate it for arccosine. The recurrence
makes bₖ positive for even k and gives it the sign of a for odd k.
Since bₖ′ = (k+1)bₖ₊₁, extrema occur at endpoints or at zero.
Enclose the coefficient of the first omitted degree at these points
over the full input range. Multiply by that power of the displacement
to enclose the Lagrange remainder. Add all errors from polynomial
substitution. Close to ±1, coefficients and remainders can grow
rapidly and intermediate values can exceed arithmetic limits.

The [inverse angle tests](../../crates/numkit/tests/real/taylor_inverse_circular.rs) compare
against Arb and check that arccosine at 1 − 10⁻⁸⁰ has positive lower
bound and width below 10⁻¹¹⁵ at 80 significant digits.

```sh
cargo test --locked --features real,solve --test real taylor_inverse_circular::
```

### General operations

- The identity has polynomial c + h and zero remainder. Constants
  use a rounded interval for their only nonzero coefficient.
- For `Y.ln()` and `Y.sqrt()`, start with the full range of Y, including
  its error. Logarithm requires positive values, square root nonnegative
  values. A wholly invalid range gives `RealError::Domain`. If the
  enclosure includes both valid and invalid values, the result is
  `RealError::Unresolved`. When the range is [0, b], the square root
  derivative can be singular. Use the zero polynomial and put the
  complete range [0, √b] in the remainder. This preserves singleton zero.
- For a strictly positive range, choose a at the midpoint of the constant
  coefficient if it belongs to the range, or the range midpoint otherwise.
  The [shared recurrence](../../crates/numkit/src/real/taylor/positive.rs) takes D = (Y − a)/a.
  The constant is ln(a) or √a. For k ≥ 1 the coefficient of Dᵏ is
  (−1)^(k−1)/k for logarithm or √a times binom(1/2, k) for square root.
  Use Horner products with all truncation and remainder terms.
  The derivative form of Taylor's theorem places the next error at some
  ξ between a and Y. With m = n + 1, evaluate the same coefficient of
  degree m at ξ and multiply by ((Y − a)/ξ)^m. Enclose ξ over the full
  positive range. This bound holds even if |D| exceeds one, though wide
  ranges can give large errors or exceed arithmetic limits. The constants,
  rational weights and final derivative bound use 24 extra digits.
  The [tests](../../crates/numkit/tests/real/taylor_positive.rs) check 336 rational logarithm
  witnesses, 336 square-root inequalities, the signed first-order errors,
  coefficients through order 16, cancellation, zero and [Arb references](../../crates/numkit/tests/real/reference-v1.txt).
- Sums and differences combine like powers and remainders. Use the
  fixed coefficients of each operand to witness the new coefficients.
- For (P + R)(Q + S) the convolution supplies PQ. Keep powers up to
  n. Add the range of the discarded powers and the ranges of P S and
  (Q + S) R to the new remainder. This includes the R S term. The
  retained coefficients are still fixed by the two input polynomials.
- For `Y.recip()`, require the full range of Y including its remainder
  to exclude zero. A singleton zero gives `RealError::Domain`. If the
  enclosure contains zero and other values, return `RealError::Unresolved`.
  Choose a at the midpoint of the constant coefficient when this point
  belongs to the certified range. Otherwise use the midpoint of the
  range, ensuring that a is nonzero. Put D = (a − Y)/a. The finite
  identity 1/Y = (1 + D + … + Dⁿ)/a + D^(n+1)/Y holds for either sign
  and for any magnitude of D. Use Horner products with their complete
  errors and divide the coefficients and remainder together. Bound the
  last term directly from the original range with 24 extra digits and
  add it to the uniform remainder. Even powers of D preserve their
  nonnegative sign. Large displacements can give wide results or exceed
  arithmetic limits. For `X.div(&Y)`, require a shared seed and use the
  product rule on X and the reciprocal model. The [quotient tests](../../crates/numkit/tests/real/taylor_quotient.rs)
  check 3,024 exact grid witnesses by cross multiplication, a geometric
  ratio of magnitude two, signed errors and cancellation in Y/Y − 1.
- For an integer power `Y.powi(e)`, use the constant one for e = 0,
  including at Y = 0. For negative e, first enclose the reciprocal on
  the whole seed domain, with the same zero and error rules as above.
  Take the unsigned magnitude so that the minimum signed exponent is
  representable. Start with the base at the leading one bit. For each
  further bit b, square the accumulated model and multiply once more
  by the base if b = 1. The exponent represented by the prefix changes
  from j to 2j + b. Each product keeps low coefficients and propagates
  all its remainder terms. No truncation is applied to the exponent.
  For `i32::MIN` there are 31 squarings. Every other nonzero exponent
  needs at most 30 squarings and 30 additional products. A negative
  power also uses at most n products for the reciprocal. Arithmetic
  limits still apply, and repeated multiplication can widen enclosures.
  The [power tests](../../crates/numkit/tests/real/taylor_quotient.rs) cover both signed extremes,
  shifted high powers, cancellation, zero crossing and 2,688 exact samples.
- Compute power ranges using integer interval powers. In particular,
  even powers stay nonnegative across zero. Compose polynomials by
  Horner evaluation with the preceding operations.
- For sine and cosine in radians, `sin_cos()` returns two models
  sharing the input seed. Call `sin()` or `cos()` for just one result.
  The [paired recurrence](../../crates/numkit/src/real/taylor/trigonometric.rs) chooses a
  midpoint a of the constant coefficient of Y and sets D = Y − a.
  Enclose (s₀, c₀) = (sin a, cos a) once. Starting with these constants,
  replace (s, c) simultaneously by (s₀ + D c / k, c₀ − D s / k) for
  k descending from n to 1. Since the derivative of (sin, cos) is
  (cos, −sin), this evaluates the two Taylor polynomials through degree n.
  Each product carries all discarded powers and errors, and division
  scales the retained coefficients and the remainder together.
  Every higher derivative of either function lies in [−1, 1]. For each
  model add [−1, 1] D^(n+1)/(n+1)! to the remainder by Taylor's theorem,
  using the full range of D including input error. The center evaluation
  and final power bound use 24 extra digits. The center must reduce to
  magnitude at most 1/2 within 32 halvings. Arithmetic limits still apply.
- The same recurrence handles `sinh_cosh()`, `sinh()` and `cosh()`.
  Use the derivative map (s, c) ↦ (c, s), adding the scaled sine term
  to c₀. The derivatives of order m = n + 1 are (sinh, cosh) for even m
  and (cosh, sinh) for odd m. Bound each derivative on the hull of a and
  the full range of Y. Sinh increases throughout the hull. Cosh has its
  minimum at zero if the hull includes zero. Enclose the endpoint values
  and include one in the cosh enclosure in that case. This covers every
  possible Lagrange point, even if the uniform input error shifts the
  whole image to one side of a. Multiply each derivative bound by
  D^m/m! and add it to the corresponding uniform remainder.
  The paired point kernel is used once at a and once at each distinct
  remaining endpoint. All these points must reduce within 32 halvings.
- For exp(Y), choose a finite point a in the constant coefficient
  and put D = Y − a. Evaluate exp(a) times the first n + 1 terms of
  the exponential series in D, enclosing truncation after each
  product. Taylor's theorem bounds the remaining error by the range
  of exp(H) D^(n+1)/(n+1)!, where H is the hull of a and the full
  range of Y. Both exponentials use certified endpoint rounding.
- Integrate each power analytically over the requested interval.
  The fixed coefficient can be taken outside the integral, even when
  the weight vanishes by symmetry. Bound the integral of r(x) by
  multiplying the remainder interval by the signed width. This encloses
  the integral of the modelled function between the requested endpoints.
  Changing the domain endpoints can change the value of an integral
  in either direction. For a specified integration interval, choose
  enough precision that the seed domain matches it exactly.

## Compose two models

Use `outer.compose(&inner)` to model F(G(x)) when `outer` models F and
`inner` models G. The models may come from independent seeds or from
the same seed. The result has the **inner** domain, center, order and
working precision. It shares the inner seed, so you can add it to x.
For example, seed x on [−1, 1] at order four and y on [2, 8] at order
two. With G(x) = x² + 3 and F(y) = y², substitution yields
9 + 6x² + x⁴. Restricting the result to [1/2, 1] gives [10.5625, 16].

First require the full inner range, including its remainder, to lie
inside the outer domain. Equality at either endpoint is allowed. Disjoint
intervals give `RealError::Domain`. Overlap without proved containment
gives `RealError::Unresolved`. Rounding or loss of correlation can make
a valid image appear too wide. Retry from the original measurements at
higher precision, raise the inner order or rebuild on a smaller domain.
Restricting a completed result with `range_on` retains its global error.

Write the outer enclosure as A(y − b) + R, where b is the outer center.
Subtract b from the inner constant coefficient with outward rounding.
The resulting model encloses G(x) − b with its original remainder.
Evaluate A by Horner's rule using the product enclosure above after each
step. Every outer coefficient participates, since a nonzero constant
term in G(x) − b lets high powers contribute to low degrees. The inner
model's order limits the retained polynomial at each multiplication.

For fixed witness coefficients in both models, those same operations
supply one fixed set of coefficients for the composition. The product
rule bounds the discarded powers and all terms involving earlier errors.
Containment of G(x) in the outer domain guarantees that the remaining
outer error at G(x) belongs to R for every x. Add R once to the new
uniform remainder. It can vary with x and must stay separate from the
constant coefficient, including when integrating the composed model.
All modelled functions here are continuous. For outer order m and inner
order n this takes O(m n²) arithmetic operations and O(n) extra storage.

## Limits and evidence

### Tangent and hyperbolic tangent

Use [`tan()` in radians and `tanh()`](../../crates/numkit/src/real/taylor/tangents.rs).
Tangent first checks that the width of the entire argument range
including the remainder is strictly less than a certified lower bound
for π. Both endpoint cosines must have the same strict sign. Consecutive
zeros of cosine are π apart and each changes the sign, so the two tests
exclude every pole. Either check by itself can miss a pole. Report
`RealError::Unresolved` if a possible pole remains, since a model's
range may include values its argument never takes. The existing circular
reduction limit of 32 halvings to magnitude at most 1/2 still applies.

Both functions increase on the certified range. Enclose their values
at the endpoints and take the hull. Let σ = 1 for tan and −1 for tanh.
From f′ = 1 + σ f², the Taylor coefficients at any point satisfy

    c₀ = f(x)
    c₁ = 1 + σ c₀²
    (k+1)cₖ₊₁ = σ sum_{j=0}^k cⱼ cₖ₋ⱼ    for k ≥ 1.

Apply this recurrence at a point inside the range and substitute the
full displacement model by Horner evaluation. Repeat the recurrence
over the hull of function values to bound the first omitted coefficient
at every possible Lagrange point. Multiply by the corresponding power
of the displacement range and add to the polynomial error. Wide ranges
or arguments close to a pole can give broad bounds or arithmetic errors.

With p equal to the working precision plus 24 guard digits, for x ≥ 2p
we have 0 < 1 − tanh(x) < 2 exp(−4p) < 2 × 10⁻ᵖ. Use odd symmetry
for negative x. If the full range lies on one such side the model keeps
the limiting constant and a signed remainder, avoiding large powers.

The [tests](../../crates/numkit/tests/real/taylor_tangents.rs) compare rational coefficients and
Arb values and check nonlinear inputs, one or two poles, both sides
of π/2 at very short distances and the signed limits at large magnitude.

```sh
cargo test --locked --features real,solve --test real taylor_tangents::
```

### General limits

`TaylorModel` orders are `1..=(i32::MAX / 2)` while `BallPolynomial`
supports `0..i32::MAX` as capacity permits,
precision up to `Context::MAX_PRECISION` (or `binary::Context::MAX_PRECISION`),
and polynomial inputs are bounded by available storage. Endpoint
arithmetic and point certification can impose further limits.

### Principal arctangent in radians

[`atan()`](../../crates/numkit/src/real/taylor/arctangent.rs) keeps the original seed, order n
and precision. Let a be the midpoint of the constant coefficient of Y.
Use s = 1 for |a| ≤ 1 and s = a otherwise. For d = (Y − a)/s, substitute
the full model of d into the degree n Taylor polynomial of
f(t) = atan(a + s t) at t = 0. Evaluate f(0) with the validated
[point kernel](../../crates/numkit/src/real/series/inverse.rs). The polynomial product rule
accounts for both the input remainder and each truncated product.

Write bₖ = k cₖ for the nonconstant coefficients cₖ. Comparing powers
in (1 + (a + s t)²) f′(t) = s gives b₀ = 0, b₁ = s/(1+a²) and

    bₖ₊₁ = −(2as bₖ + s² bₖ₋₁)/(1+a²).

For |a| > 1 divide numerator and denominator by a² symbolically and
use 1/a in the computation. This avoids squaring a large center.

For a rigorous error bound write f′ as s/(2i) times the difference
of the reciprocals of a − i + s t and a + i + s t. For z = a ± i
the exact remainder after n geometric terms of 1/(z + s t) is

    (−s t/z)ⁿ / (z + s t).

Since |s/z| ≤ 1, the derivative error is at most
|s| |t|ⁿ / √(1 + (a + s t)²). Integrating between 0 and d yields the
absolute error bound |s| |d|ⁿ⁺¹/(n+1). If s = a and the hull of 1
and 1 + d has a positive lower bound L, the factor |s| can be
replaced by 1/L when tighter. The hull includes every intermediate
1 + t. A possible crossing of zero, even due to rounding, leaves
the universal |s| factor in place. This finite identity also works
outside the convergence disk. Wide domains can give large errors
or exceed arithmetic limits in powers of the displacement.

The [arctangent tests](../../crates/numkit/tests/real/taylor_arctangent.rs) use Arb values and
rational alternating sums, including signs, tiny offsets, nonlinear
inputs, centers of magnitude 10⁸⁰ and 10⁸⁰⁰ and a zero crossing.

```sh
cargo test --locked --features real,solve --test real taylor_arctangent::
```

### Other model tests

The coefficients bound the retained polynomial only. The remainder
places no bound on derivatives of the error. Wide domains or long
chains of products can give wide bounds even with high precision.

The [trigonometric tests](../../crates/numkit/tests/real/taylor_trigonometric.rs) check all 16
orders against the derivative cycle at zero. They use the real-axis
[Acb values](../../crates/numkit/tests/real/complex_functions.txt) for direct and nonlinear inputs
and the [Arb sine reference](../../crates/numkit/tests/real/reference-v1.txt) at 2³¹. Further
checks include cancellation of the linear term in sin(x) − x, the
identity sin²(x) + cos²(x) = 1, integration, a rounded constant
coefficient and failure above the reduction limit.

```sh
cargo test --locked --features real,solve --test real taylor_trigonometric::
```

The [hyperbolic tests](../../crates/numkit/tests/real/taylor_hyperbolic.rs) use the imaginary
axis of the same Acb fixture, since sin(ik) = i sinh(k) and cos(ik) =
cosh(k). They check the coefficient and remainder signs, nonlinear
substitution, cosh²(x) − sinh²(x), integration and the reduction limit
on the derivative hull. A separate unit test shifts a singleton across
zero to check the minimum of cosh between equal endpoint values.

```sh
cargo test --locked --features real,solve --test real taylor_hyperbolic::
```

The [tests](../../crates/numkit/tests/real/taylor.rs) check the two ranges above, independent
measurements, discarded powers, products of nonzero remainders and
2,355 exact polynomial samples. They compare exp(x) and exp(x − x⁴)
at nine points and five orders against [Arb bounds](../../crates/numkit/tests/real/taylor.txt).
They also check the exponential integral on [0, 1] against independent
bounds for e − 1. At order 16 and 40 working digits its width is below
2 × 10⁻¹⁹.

The [substitution tests](../../crates/numkit/tests/real/taylor_composition.rs) cover shifts of
center, independent and shared seeds, signed remainders, endpoints and
partial overlap. They include a degree-256 composition, 604 exact grid
samples across four precision and order pairs and 36 comparisons against
the same Arb bounds for exp(x − x⁴).

Run from the repository root. Fixture regeneration uses python-flint
0.9.0 with FLINT 3.6.0.

```sh
python3 -B tools/real/taylor.py | diff - crates/numkit/tests/real/taylor.txt
cargo test --locked --features real,solve --test real -- taylor:: taylor_composition::
```

## Adaptive integration with a panel budget

Call [`integrate_taylor`](../../crates/numkit/src/real/taylor/quadrature.rs) with exact
endpoints, order, precision, absolute enclosure width, panel budget
and a callback. Build the integrand on the supplied identity model.
For example, `|x| x.mul(x)` models x². The callback must enclose the
same integrable function on every call over the full outward-rounded
seed domain. This can require enclosing the function beyond the desired
integration limits. The library checks seed identity and rejects disjoint
integral enclosures. It cannot check the full mathematical obligation.

Start with the exact interval between the limits. Each split replaces
one panel [a, b] by [a, c] and [c, b] with a < c < b. Choose the panel
of largest upward-rounded integral width among those with a positive
width and a strictly interior seed center c. Rebuild the model on
each child and integrate only between that child's exact endpoints.
The widened seed domains can overlap beyond c. The integration panels
share just the one endpoint, which contributes zero to the integral.

Sum the integrals of each complete partition with outward rounding
and 24 guard digits, then round to the requested precision. Intersect
this enclosure with the previous one. Both enclose the same integral,
so the intersection preserves containment even if the latest sum is
wider. Apply the sign of the requested orientation at the end. Equal
limits give exact zero with no callback after argument validation.

Inspect the returned `stop` field. `Target` certifies that the full
width is at most the target. `Budget` and `Stalled` also return valid
bounds on the entire integral, but leave the target unconfirmed.
`Stalled` means every panel is exact or lacks an interior center.
Arithmetic or callback errors propagate. The panel budget ranges from
1 through 256. For m final panels of positive length the algorithm uses
2m − 1 callback evaluations, O(m) storage and O(m²) total work to scan,
insert and sum the partitions, excluding the cost of model construction.

For x² on [0, 1] at order one with exact centers, a panel of length d
has an omitted h² term in [0, d²/4]. It contributes width d³/4.
With four equal panels that gives a total width of 1/64, enough for
a target of 0.02. The [tests](../../crates/numkit/tests/real/taylor_quadrature.rs) check the
width formula and containment of the exact integral 1/3. They also
exercise unequal uncertainty, reversal, rounded outer limits, invalid
callbacks and retention of a tighter previous enclosure.

```sh
cargo test --locked --features real,solve --test real taylor_quadrature::
```
