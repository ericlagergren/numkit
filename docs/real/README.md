# Real enclosures

Use `numkit::real` when you need a guaranteed interval around a real
expression and may want to refine it later. It requires the `real`
feature and works in `no_std` programs.

From the workspace root, run `cargo test --locked --features real,solve --test real`.

```rust
use numkit::real::{DecimalReal, RealError};

fn main() -> Result<(), RealError> {
    let side = DecimalReal::from(2).sqrt();
    let perimeter = DecimalReal::from(4) * side;
    assert_eq!(perimeter.enclose(3)?.to_string(), "[5.656, 5.657]");
    let finer = perimeter.enclose(30)?;
    assert!(!finer.is_singleton());
    Ok(())
}
```

## Choose the radix

`Real<Decimal>` and `Real<binary::Float>` use the same lazy evaluator. The
endpoint type selects the arithmetic for every refinement pass, including
the outward rounding of intermediate intervals. Use `DecimalReal` or
`BinaryReal` when the compiler cannot infer the radix from the result.
For example, an untyped `Real::from(2)` needs a type annotation.

| Type | Precision unit | Maximum width for `enclose(n)` | Rounding context |
|---|---|---|---|
| `DecimalReal` | decimal digit | 10⁻ⁿ | `numkit::Context` |
| `BinaryReal` | bit | 2⁻ⁿ | `numkit::binary::Context` |

```rust
use numkit::binary::{Context, Float};
use numkit::real::{Bounds, Real};

fn main() -> Result<(), numkit::real::RealError> {
    let root = Real::<Float>::from(2).sqrt();
    let bounds: Bounds<Float> = root.enclose(128)?;
    let (lo, hi) = bounds.as_bounds();
    assert!(lo * lo < Float::from(2) && hi * hi > Float::from(2));
    let value = root.round_with(&Context::BINARY64)?;
    assert_eq!(value, Float::from(core::f64::consts::SQRT_2));
    Ok(())
}
```

`Real::from_exact` stores a finite endpoint directly. A decimal input to
`BinaryReal::try_from` stays exact through a rational representation, so
0.1 can be refined beyond any initial binary precision. Both signs of input
zero denote one mathematical zero. Cross-radix inputs are subject to the
exact conversion limits in
[`numkit`](../../SUPPORT.md#binary-floating-point). Native binary inputs
do not require decimal expansion.

For measurements choose `DecimalSet` or `BinarySet`, or let `RealSet::from`
infer the radix from an interval or ball. A `RealSet<T>` keeps the same
endpoint type in its images, affine forms and [Taylor models](TAYLOR.md).
The [complex box](../../docs/complex-boxes.md) traits accept
`Complex<Ball<T>>` with either endpoint type. Here `p` counts significant
decimal digits or bits, independently of the uncertainty in the input.

```rust
use numkit::{Ball, Complex, binary::Float};
use numkit::real::{BinarySet, ComplexBoxFunctions, RealError};

let input = Ball::new(Float::ZERO, Float::from(0.25))?;
let x = BinarySet::from(input.clone());
let t = x.taylor(8, 80)?.ok_or(RealError::Domain)?;
assert!(t.exp()?.range()?.contains(Float::ONE));

let z = Complex::new(input, Ball::new(Float::ZERO, Float::ZERO)?);
assert!(z.exp_at(80)?.contains(&Complex::new(Float::ONE, Float::ZERO)));
# Ok::<(), RealError>(())
```

Elementary ranges, Gaussian functions, Taylor arithmetic and complex
boxes use the selected radix throughout. Some [specialized measured
functions](../../crates/numkit/src/real/sets/binary.rs), including gamma, beta, Bessel and
hypergeometric functions, use certified decimal kernels. Binary inputs
and parameters convert exactly before domain checks. The output endpoints
round outward to the requested bit precision. These methods can fail if
exact conversion exceeds its limits or the requested precision exceeds
the kernel's decimal budget. For example, the 34-digit limit on inverse
gamma permits up to 112 bits.

## Choose the input contract

- A finite `Decimal`, `binary::Float`, `Rational` or `QuadraticSurd` denotes one exact
  number. A `Real` can refine bounds by recomputing from these inputs.
- A caller providing a `ComputableReal` implementation must guarantee that
  every successful `enclose(d)` contains the same point with absolute width
  at most 10⁻ᵈ for decimal or 2⁻ᵈ for binary. Successive intervals need not be nested. Return an error
  when unable to certify that contract. A consumer cannot verify the
  underlying point from the endpoints alone.
- Use [`RealSet`](../../crates/numkit/src/real/sets.rs) for a measured interval or ball. Every
  point in the input remains possible. Retain that source for each retry.
  `bounds_at(p)` rounds outward at **p significant digits or bits**. A measurement
  of [1.24, 1.25] still spans two cent values at any precision.
- Import [`ComplexBoxHyperbolic`](../../crates/numkit/src/real/complex_hyperbolic.rs) for
  `sinh_at(p)`, `cosh_at(p)` and `sinh_cosh_at(p)` on
  `Complex<Ball<T>>`. The [paired method](../complex-boxes.md#hyperbolic-sine-and-cosine)
  shares real range calculations.
- Import [`ComplexBoxFunctions`](../../crates/numkit/src/real/complex.rs) for `exp_at(p)`, `sin_at(p)`,
  `cos_at(p)` and `sin_cos_at(p)` on a [Cartesian box](../complex-boxes.md)
  of type `Complex<Ball<T>>`. The output covers the whole input at
  the requested precision per component.
- Import [`ComplexBoxTangents`](../../crates/numkit/src/real/complex.rs) for `tan_at(p)` and
  `tanh_at(p)` on the same type. These calls enclose a whole box only
  after excluding [poles](../complex-boxes.md#tangent-and-hyperbolic-tangent).
  A certified pole returns `RealError::Domain`. If the bounds leave a
  pole possible, retry `RealError::Unresolved` at higher precision.

### Shared measurements

For repeated measurements, call [`affine()`](../../crates/numkit/src/real/affine.rs) once per
independent input. Reuse the returned form or a clone in each occurrence.
For example, if `x` represents [0, 1], the affine product of `x` and
`1 − x` encloses [0, 1/4]. Independent interval multiplication gives
[0, 1]. Calling `affine()` twice on the same interval creates two
independent variables.

Affine addition and subtraction combine exact rational coefficients.
Multiplication keeps the linear terms and adds a new uncertainty for the
quadratic terms. Clone the computed product to reuse that uncertainty.
The [tests](../../crates/numkit/tests/real/affine.rs) exercise cancellation, independent inputs
and outward rounding. The result can overestimate the true range.
`exact_bounds()` returns the rational endpoints of the enclosure and
`bounds_at(p)` rounds them outward. Empty inputs propagate. The storage needed grows with the number of independent
noise symbols and with the exact rational coefficients.

### Measured sets

Each `*_at(p)` call computes an outward image at the requested output
precision. Kernels can use additional working digits. The `SetImage`
variants below convey domain coverage.
Some functions still impose implementation limits on precision, parameters
or argument range. For example, [inverse gamma](GAMMA.md) supports up to
34 decimal digits or 112 binary bits, and the [generalized hypergeometric
series](PFQ.md) has bounded parameter lists and argument ranges. These
restrictions are tracked in [#1085](https://github.com/ericlagergren/numkit/issues/1085).

Use [`gamma_real_at(p)`](GAMMA_STRIPS.md) for signed real Γ on
x ≥ −64, excluding the nonpositive integer poles. A measurement
crossing a pole can yield two disjoint rays.

For [Γ and ln Γ](COMPLETE_GAMMA.md) on positive inputs, use
`gamma_at(p)` and `ln_gamma_at(p)`. Both include the stationary
minimum near 1.46163 when it lies inside the measurement.
For [Euler beta](COMPLETE_GAMMA.md#complete-euler-beta) on two
independent positive shapes use `x.beta_at(&y, p)` or `x.ln_beta_at(&y, p)`.

[`digamma_at(p)`](DIGAMMA.md) bounds ψ on increasing branches for
x ≥ −64. A nonpositive integer in the measurement can split the
image into two rays. Exact pole contact determines domain coverage.
[`polygamma_at(n, p)`](DIGAMMA.md#positive-orders) uses the same
operation at order zero and supports positive arguments at orders
1 through 32. `trigamma_at(p)` selects order one.

`square_at(p)` uses one variable. For [−2, 3] it gives [0, 9].
`product_at(&other, p)` takes independent values and can give [−6, 9]
even when both inputs refer to the same object. Cloning or sharing a point
expression does not establish dependency in interval arithmetic either.

For the [Airy functions](AIRY.md), use `x.airy_ai_at(p)` or
`x.airy_bi_at(p)` on measurements in [−32, 32]. On negative intervals
the bounds cover extrema between the two measured endpoints.

[BallPolynomial](../../crates/numkit/src/real/polynomial.rs) encloses coefficients of products,
compositions and Taylor shifts. Use `mul_truncated_at` for a formal
product through a chosen degree. To bound its value as well, use
`truncated_product_on` with a closed interval. The result includes
the retained polynomial, a [tail bound](EVIDENCE.md#finite-polynomial-products)
valid on that interval and a `bounds_at` method combining the two.

[`ComplexBallPolynomial`](../../crates/numkit/src/real/complex_polynomial.rs) accepts descending
`Complex<Ball<Decimal>>` coefficients. Call `evaluate_with_derivative_at(&z, p)`
for [simultaneous Horner bounds](EVIDENCE.md#complex-ball-polynomials)
over an entire Cartesian box. Products, sums, differences, composition
and Taylor shifts enclose each resulting coefficient. Use
`truncated_product_on(&rhs, order, &domain, p)` to retain a
[uniform complex tail](EVIDENCE.md#complex-product-remainders).
The returned `TruncatedComplexPolynomial` combines the retained terms
and the tail in `bounds_at(p)` or `bounds_on(&sub_box, p)`.
Use `mul_truncated_at` for formal coefficients alone.

For analytic reciprocal and principal logarithm bounds on complex
polynomials, use `truncated_recip_on(order, &domain, p)` and
`truncated_ln_on(order, &domain, p)`. Each returns the Taylor prefix
and a [uniform modulus bound](EVIDENCE.md#complex-reciprocal-and-logarithm-remainders)
on the omitted terms. Keep the domain and enlarge both components
of the prefix image on any sub-box by that bound. An inconclusive
disk test gives `RealError::Unresolved`.

For the principal square root and its reciprocal on a complex
polynomial, use `sqrt_series_at(order, p)` or `recip_sqrt_series_at(order, p)`.
The constant box must avoid the closed nonpositive real axis.
`truncated_sqrt_on(order, &domain, p)` and `truncated_recip_sqrt_on(order, &domain, p)`
also certify a [uniform modulus bound](EVIDENCE.md#complex-square-root-remainders)
on the omitted terms. Keep the domain and enlarge both components of
the evaluated prefix by that bound.

On a complex polynomial, call `recip_series_at(order, p)`,
`exp_series_at(order, p)`, `ln_series_at(order, p)`,
`sin_cos_series_at(order, p)` or `sinh_cosh_series_at(order, p)`
for formal coefficients through degree
`order` (0 to 64). The reciprocal requires a constant box excluding
zero. The logarithm requires a constant box avoiding the closed
nonpositive real axis. These [local recurrences](EVIDENCE.md#complex-formal-series)
guarantee coefficients only, even at order zero.

For the principal inverse tangents use `atan_series_at(order, p)` or
`atanh_series_at(order, p)`. The analytic branch must avoid both cuts,
including their endpoints. The calls `truncated_atan_on(order, &domain, p)`
and `truncated_atanh_on(order, &domain, p)` also return a
[uniform modulus bound](EVIDENCE.md#complex-inverse-tangent-remainders).
Enlarge both components of the polynomial image by that bound.

For the exponential of a finite complex polynomial, use
`truncated_exp_on(order, &domain, p)`. The result pairs the retained
polynomial with a [uniform modulus bound](EVIDENCE.md#complex-exponential-remainders)
on the omitted terms. Evaluate the polynomial on a sub-box of the
original domain, then enlarge each component by that bound. Keep the
domain alongside the result.

For complex sine and cosine in radians, call
`truncated_sin_cos_on(order, &domain, p)`. The result contains the
sine and cosine polynomials in that order and a [joint error bound](EVIDENCE.md#complex-sine-and-cosine-remainders).
Apply the full bound to each Cartesian component of either evaluated
polynomial inside the original domain.

For complex hyperbolic sine and cosine, use
`truncated_sinh_cosh_on(order, &domain, p)`. The two polynomials
come in that order, followed by a [joint error bound](EVIDENCE.md#complex-hyperbolic-remainders).
Apply it to both components just as for sine and cosine.

For complex tangent in radians or hyperbolic tangent, use
`tan_series_at(order, p)` or `tanh_series_at(order, p)` for coefficients.
With `truncated_tan_on(order, &domain, p)` or `truncated_tanh_on(order, &domain, p)`,
enlarge both components of the polynomial image by the returned modulus
bound. An inconclusive [pole check](EVIDENCE.md#complex-tangent-remainders)
on the covering disk gives `RealError::Unresolved`.

For a [formal power series](../../crates/numkit/src/real/polynomial/formal.rs) about zero,
`recip_series_at`, `exp_series_at`, `ln_series_at`, `sin_cos_series_at`
and `sinh_cosh_series_at`
take the highest retained degree and a positive decimal context precision.
The degree and coefficient storage must fit the implementation's integer
and allocation ranges. The reciprocal requires a constant interval excluding
zero and the logarithm requires a positive constant interval.
The [coefficient bounds](EVIDENCE.md#formal-power-series) cover every
choice of the input coefficients. Evaluating the returned polynomial
does not bound the analytic function without a separate remainder.

For a strictly positive constant coefficient, use `sqrt_series_at` and
`recip_sqrt_series_at` for the square root and reciprocal square root.
`truncated_sqrt_on(order, &domain, p)` and
`truncated_recip_sqrt_on(order, &domain, p)` return models with
[signed error bounds](EVIDENCE.md#positive-square-roots-and-reciprocal-square-roots).
Both require positivity over the full interval joining zero to the domain.

For real `asin`, `acos`, `asinh` and `acosh`, call `asin_series_at(order, p)`
or the corresponding method for the other functions. For [signed
remainders](EVIDENCE.md#inverse-sine-and-cosine-series) use
`truncated_asin_on(order, &domain, p)` and its counterparts. Constant
polynomials can include finite branch endpoints such as acos(1).
For a nonconstant polynomial, the path from zero to the domain must
stay strictly inside the function's real domain.

For the exponential of a finite ball polynomial, use
`truncated_exp_on(order, &domain, p)` to add a [uniform analytic
tail](EVIDENCE.md#exponential-remainder). For sine and cosine in radians,
`truncated_sin_cos_on(order, &domain, p)` returns a pair with a [shared
bound on the joint error](EVIDENCE.md#sine-and-cosine-remainders).
For hyperbolic sine and cosine, `truncated_sinh_cosh_on(order, &domain, p)`
returns a pair with a [shared tail accounting for exponential growth](EVIDENCE.md#hyperbolic-sine-and-cosine-remainders).
For a [signed remainder](EVIDENCE.md#reciprocal-and-logarithm-remainders),
use `truncated_recip_on` or `truncated_ln_on` with the same arguments.
The polynomial must stay away from zero on the entire path from zero to
the domain, and must be positive for the logarithm.

For tangent in radians and hyperbolic tangent, use `tan_series_at`
and `tanh_series_at` for coefficients, or `truncated_tan_on` and
`truncated_tanh_on` for [signed error bounds](EVIDENCE.md#tangent-and-hyperbolic-tangent-remainders).
The tangent model requires proof that the cosine stays away from zero
all the way from the expansion point to the domain. A pole between
zero and an otherwise safe interval gives `RealError::Unresolved`.

Each result is a `TruncatedPolynomial`, as for `truncated_product_on`.
The original `TruncatedProduct` name remains an alias. Use `bounds_at`
for the whole domain or `bounds_on` for a subinterval with the same tail.

For real inverse tangents, `atan_series_at(order, p)` and
`atanh_series_at(order, p)` give the coefficients about zero.
Use `truncated_atan_on(order, &domain, p)` or `truncated_atanh_on`
to include the [signed error](EVIDENCE.md#real-inverse-tangent-series).
For example, an order-one model of atan(x) remains valid at x = 2.
The atanh model requires −1 < P(x) < 1 on the entire interval joining
zero to the domain. A possible pole along that path gives `Unresolved`.

Use `integral_at(p)` to [integrate the model](EVIDENCE.md#integrals-of-ball-polynomials)
on its entire domain, including its signed tail. The method
`integral_between(&a, &b, p)` accepts either orientation inside that domain.
The same method on a finite `BallPolynomial` integrates only its terms.

For a [polynomial in one variable](../../crates/numkit/src/real/sets/polynomial.rs), pass
independent `Ball<T>` coefficients in descending power order to
`polynomial_at(coefficients, p, depth)`. A zero radius gives an exact
coefficient. `polynomial_derivative_at` bounds the first derivative.
Both methods use Bernstein control points and optional subdivision.
For x(1 − x) on [0, 1] the initial hull is [0, 0.5]. One split gives
[0, 0.25], the exact range. Coefficient storage grows with the degree,
and [subdivision depth](EVIDENCE.md#polynomial-ranges) is limited to 16.

For real roots of a `BallPolynomial`, use
[`isolate_roots_at(&domain, p, max_nodes)`](EVIDENCE.md#real-root-isolation-for-ball-polynomials).
Each interval in `simple` contains one simple root for every allowed
polynomial. Check `is_complete()` before treating the length as an exact
root count. The disjoint `unresolved` intervals retain all other possible
roots, including any regions the node budget left unvisited.

For a single candidate, use
[`refine_simple_root_at(&candidate, p, &tolerance, max_steps)`](EVIDENCE.md#refining-a-simple-real-root).
It rechecks the root count and returns a narrower or equal enclosure.
`width` bounds its width from above. `minimum_width` bounds the spread
of the family's roots from below. A stop of `Uncertainty` proves that
no uniform enclosure meets the target, even with higher precision.

For repeated uses of one measurement, [Taylor models](TAYLOR.md)
retain the dependence through sums, products, polynomial composition
and exponentials. Each model includes an interval remainder for the
whole domain. It also supplies an integral bound. Use
[`outer.compose(&inner)`](TAYLOR.md#compose-two-models) to substitute
another model, including one from a different seed. The inner range
must fit in the outer domain. The result shares the inner seed.

For a measured parameter m, use [complete elliptic integrals](ELLIPTIC.md)
`m.elliptic_k_at(p)` and `m.elliptic_e_at(p)`. On [0, 1] the first kind
gives an upper ray starting at π/2, while the second kind stays in [1, π/2].
For the third kind use `n.elliptic_pi_at(&m, p)` with an independent
measurement of the characteristic n. Either coordinate can reach a pole.
For [incomplete integrals](ELLIPTIC.md#incomplete-integrals), supply a
measured amplitude in radians. Each input must lie in [−1, 1].

`sqrt_at(p)` uses the nonnegative part and `quotient_at(&other, p)` excludes
zero divisors. [Dirichlet beta](DIRICHLET.md) has no real pole.
`s.dirichlet_beta_at(p)` accepts nonnegative ranges and selected
negative integer points. Unsupported inputs give `RealError::Limit`.
Match on `SetImage` before using a result.

| Result | Guarantee |
| --- | --- |
| `Empty` | No input tuples exist. |
| `Undefined` | Input tuples exist, but none are valid. |
| `Defined(bounds)` | Every tuple is valid and the bounds enclose all outputs. |
| `Partial(range)` | Both valid and invalid tuples exist. The range encloses every valid output, possibly as two unbounded rays. |

For example, the [second-kind Bessel functions](BESSEL-SECOND.md)
`x.bessel_y_at(0, p)` and `x.bessel_k_at(0, p)` on [0, 1] give partial
rays unbounded below and above respectively.
Their [Hankel counterparts](BESSEL-SECOND.md#cartesian-hankel-enclosures)
`x.hankel_1_at(n, p)` and `x.hankel_2_at(n, p)` return a `ComplexSetImage`
with separate real and imaginary bounds.

The quotient [2, 4] / [−3, 6] at precision two gives the partial range
(−∞, −0.66] ∪ [0.33, +∞). Dividing by [0, 0] is undefined. When rounding
alone introduces a zero divisor, the operation returns
`Err(RealError::Unresolved)`. Increasing precision can resolve that case.

Near zero, use `x.exp_m1()` for exp(x) − 1 and `x.ln_1p()` for ln(1 + x).
The [lazy expressions](../../crates/numkit/src/real/shifted.rs) use one mathematical zero. For |x| ≤ 1,
put t = x/2 and evaluate 2 sinh(t) (sinh(t) + cosh(t)) with the paired
series. This retains the linear term even at x = 10⁻⁵⁰⁰. At p digits,
x ≤ −3(p + 1) places exp(x) − 1 in the gap immediately above −1.
For other arguments use the exponential with repeated halving.

For −1/2 ≤ x ≤ 1, the logarithm uses twice the odd series at x/(2 + x).
For larger positive arguments use ln(x) + ln(1 + 1/x). Other valid
inputs use ln(1 + x) directly. The evaluator counts square roots and
series terms in its progress report. An unresolved input
at −1 can require more precision. A point proven at or below −1 is
outside the domain.

Measured `exp_m1_at(p)` and `ln_1p_at(p)` use these series in binary
and the [outward decimal
kernels](../math/certified-exp.md#shifted-functions-on-decimal-intervals-and-balls).
Both paths clip discarded lower endpoints before arithmetic. In
particular, the exponential can replace an interval endpoint or a ball
center at or below −3(p + 1) with a lower limit of −1. A measurement
entirely below that cutoff has the next neighbor above −1 as upper bound.
Other required endpoints and the final outputs must fit the arithmetic
range. Working precision grows as required.
If rounding alone introduces −1 into a valid logarithm input, retry the
original measurement at higher precision. The result of
`exp_m1_at(5)` at −50 is [−1, −0.99999]. Passing that result as a new
measurement to `ln_1p_at(5)` gives a partial range unbounded below.
A lazy composition can refine until it excludes the pole. See the
[tests of both cases](../../crates/numkit/tests/real/shifted.rs).

Use `exp_at(p)` and `ln_at(p)` for the natural exponential and
logarithm. Measured `x.pow_at(&y, p)` evaluates xʸ for positive x
and independent real exponents. `x.log_at(&b, p)` evaluates the
logarithm to independent positive bases other than one. If the base
can cross one, the result can contain two rays. For example, log of
2 with base in [0, 2] has the closed enclosure (−∞, 0] ∪ [1, +∞)
before decimal rounding. Invalid inputs in either measurement give
a partial image when some valid input pair exists.

For the two real inverses of w exp(w), use `x.lambert_w0_at(p)` and
`x.lambert_wm1_at(p)`. Both [Lambert W branches](LAMBERT.md) start
at −1/e. The lower branch excludes zero.

The lazy point methods for powers and logarithms are `x.pow(y)` and `x.log(b)`.
The general real power requires a strictly positive base even when the
exponent is integral. Use [integer or rational powers](#powers-and-roots)
for negative bases.
See the [domain rules and evidence](POWERS.md).

The [sine and cosine integrals](TRIG_INTEGRALS.md) use `si_at(p)`
and `ci_at(p)`. Only strictly positive arguments contribute to Ci.
Both ranges include the effects of oscillations inside the measurement.

For the [hypergeometric limit function](HYPERGEOMETRIC.md), use
`x.hyp0f1_at(b, p)` with positive integer b on measurements in [−64, 64].

For the [normalized Fresnel integrals](FRESNEL.md), call
`x.fresnel_c_at(p)` or `x.fresnel_s_at(p)` on measurements in
[−16, 16]. The result includes stationary values between endpoints.

The [circular series](../../crates/numkit/src/real/series.rs) encloses
sin and cos after reduction to [−1/2, 1/2]. After adding the tail
and after each doubling, intersect both components with [−1, 1].
The exact values stay in this range at every stage, even for an
interval of angles. This limits the growth of interval widths under
repeated squaring without changing the reduction or term counts.

For a measured angle in radians, use `sin_at(p)`, `cos_at(p)` and
`tan_at(p)`. On [1, 2], sine reaches 1 at π/2. Tangent has a pole
there, so the result encloses (−∞, tan(2)] ∪ [tan(1), +∞).
Near ±π/2 an interval can use its original endpoints for an additional
[pole test](EVIDENCE.md#ranges-of-measured-inputs) at the same precision.
If the result remains unresolved, retry the original measurement at
higher precision.
The [range tests](../../crates/numkit/tests/real/measured_functions.rs) cover both intervals and
balls. For [Jacobi elliptic functions](JACOBI.md), use
`u.jacobi_sn_at(&m, p)`, `u.jacobi_cn_at(&m, p)` or
`u.jacobi_dn_at(&m, p)`. Both the argument and squared modulus m
can vary independently.

Hyperbolic `sinh_at`, `cosh_at` and `tanh_at` also accept intervals and balls.
[Endpoint selection](../../crates/numkit/src/real/sets/trig.rs) uses the
outward-rounded measurement. If it contains zero, cosh has minimum one
and maximum at the endpoint of larger magnitude. On [−a, a] the odd
functions increase, so an upper bound u at a gives [−u, u]. Both cases
need one endpoint evaluation. Singleton zeros keep their signs for odd
functions. If the rounded magnitudes differ, sinh and tanh still need
both endpoints.

These measurements and lazy points use the same
[paired series](../../crates/numkit/src/real/series.rs). Halving brings
the magnitude to at most 1/2. Twice the magnitude bound of the first
omitted exponential term encloses each tail, since successive magnitudes
decrease by a factor of at least two. Restore the argument by doubling
after adding the tails. The cosine component is at least one, so division
for tanh is defined.

At finite precision p, the evaluator uses a direct tanh bound if
the entire input lies in [2p, ∞) or (−∞, −2p]. For x ≥ 2p, since
e > 5/2 and p ≥ 1,

    0 < 1 − tanh(x) = 2 / (exp(2x) + 1) < 2 (2/5)^(4p) < 10^(−p).

Thus [1 − R^(−p), 1] encloses the positive tail for radix R = 2 or 10.
Odd symmetry gives the negative tail. The bound needs no halvings or
series terms. The enclosure includes the limiting endpoint even though
finite arguments give values strictly between −1 and 1.

The [decimal interval and ball methods](../math/certified-exp.md#hyperbolic-sine-and-cosine-on-finite-intervals)
use a separate directed exponential reduction.

The [cross-checks](../../crates/numkit/tests/real/hyperbolic.rs) use
1024-bit MPFR bounds on exact dyadics. These include neighbors on both
sides of 1/2 and 36, where the 16-digit decimal interval implementation
switches to the large-argument tanh bound and the real evaluator at
18 digits or bits starts its tail bound. Regenerate with libmpfr6.

```sh
python3 -B tools/interval_hyperbolic.py | diff - crates/numkit/tests/real/hyperbolic.txt
cargo test --locked --features real --lib hyperbolic_endpoint_counts
cargo test --locked --features real,solve --test real hyperbolic::
```

For inverse hyperbolic functions use `asinh_at(p)`, `acosh_at(p)`
and `atanh_at(p)`. Inverse hyperbolic sine accepts all finite inputs.
The domain of acosh includes one, so [0, 1] gives the partial singleton
[0, 0]. The domain of atanh excludes both poles. On [−1, 0.6] its image
is unbounded below with upper endpoint ln(2). On [−1, 1] the partial
image is the whole real line. The [measurement tests](../../crates/numkit/tests/real/inverse_hyperbolic.rs)
check exact membership before rounding, even for a ball whose discarded
end would overflow. If rounding alone introduces a pole, retry at higher
precision within the [decimal kernels](../interval-inverse.md).

The domain of `atan_at(p)` is the real line. `asin_at(p)` and `acos_at(p)`
intersect the original interval or ball with [−1, 1] before rounding.
For example, [1, 2] has one valid arccosine input, so `acos_at` gives
a partial bounded range [0, 0]. An interval starting just above 1 is
undefined even if its rounded lower endpoint would be 1.

For [exponential integrals](EXP_INTEGRALS.md), use `ei_at(p)` and
`expint_at(n, p)`. At zero, Ei diverges to −∞ and E₀ and E₁ diverge
to +∞. Higher integer orders include the value 1/(n−1).

[Standard Cauchy probabilities](CAUCHY.md) use these same arctangent
series. For measured x, use `cauchy_cdf_at(p)` for Pr(X ≤ x) and
`cauchy_sf_at(p)` for Pr(X > x). Both methods evaluate a small tail
directly at large |x|.

For [polylogarithms](POLYLOG.md), use `x.polylog_at(s, p)` at
positive integer orders through 64. The upper boundary at one is
open for order one and closed for every higher order.

For the principal angle of (x, y), use `y.atan2(x)` on lazy points
or `y.atan2_at(&x, p)` on measurements. Angles range from −π to π in
radians. The origin is undefined. A measured rectangle containing
both the origin and other points gives a partial bounded image.
When the rectangle spans the negative x-axis cut, the interval
covers both limiting angles. For a measured interval a signed zero y selects −π or +π there.
For a lazy point an exact zero y selects +π.
A ball tangent to the axis uses its center’s sign at zero. A point
evaluation can remain unresolved if refinement cannot establish a
side of the cut. See the [angle bounds and checks](EVIDENCE.md#polar-angles).

Use `s.zeta_at(p)` for [Riemann zeta](ZETA.md) over nonnegative
measurements. The pole at one can split the image into two rays.

These [set operations](../../crates/numkit/tests/real/sets.rs) evaluate one step at a time.
For example, [`x.weierstrass_p_at(&g2, &g3, p)`](WEIERSTRASS.md)
takes three independent measurements. The local range of ℘ includes
a ray when x contains both zero and nonzero values.

They do not build a lazy graph, automatically track repeated variables,
or propagate domain information through further operations. Treating an
output interval as a new input admits every point of the enclosure and
loses the original domain history. For a retry, start at the measurement.

### Hurwitz zeta for measured shifts

Use `a.hurwitz_zeta_at(&s, p)` for [Hurwitz zeta](HURWITZ.md) at
fixed real order s and a measured shift a. Only strictly positive
shifts contribute. At positive orders, a shift interval reaching
zero from above has an upper-unbounded image.

### Gamma probabilities for measurements

Use `RealSet::gamma_p_at(n, precision)` and `RealSet::gamma_q_at` for
[regularized gamma probabilities](GAMMA.md) on the nonnegative part
of a measurement. Both support positive integer shapes through 64.

## Enclose affine trajectories

Use [`trajectory::enclose_affine`](TRAJECTORY.md) for y′ = A y + b with
up to eight components and uncertain constant coefficients. The time
interval selects all elapsed times to enclose. Include zero to cover
the path from the initial state. The returned bounds already include
the certified tail of the Taylor series.

## Integrate over a half-line

Use [`integrate_ray`](../../crates/numkit/src/real/ray.rs) with an initial finite interval and
`RaySide::Left` or `RaySide::Right`. Both integrals run from the lower
limit to the upper limit. Supply a certified integral on each finite
panel and a [pointwise bound](EVIDENCE.md#improper-integrals-on-rays)
on the entire remaining ray. Power and exponential decay are supported.
Check `ImproperStop::Target` for the requested total width. The returned
`ImproperIntegral` also records the cutoff and the separate contributions
of the finite part and tail.

## Integrate up to a finite singular endpoint

Use [`integrate_endpoint`](../../crates/numkit/src/real/ray/endpoint.rs) with a closed initial panel
and an open endpoint strictly to its left or right. Supply certified
panel integrals and a signed [`EndpointPower` envelope](EVIDENCE.md#finite-endpoint-singularities)
at each cutoff. Its power law uses the exact distance from the cutoff
to the endpoint. Enclose that distance outward if you need it to prove
the envelope. Check `ImproperStop::Target` for the combined width.

## Check a nonlinear system

For a differential equation, use [`picard::enclose_step`](PICARD.md)
to prove existence and uniqueness and enclose the path and final state.

Use [`krawczyk::certify`](../../crates/numkit/src/real/krawczyk.rs) for a square system of one
through `krawczyk::MAX_DIMENSION` equations. Supply a candidate point in a closed box, a
numerical approximation to the inverse Jacobian, and two callbacks.
Enclose the residual at that point and the Jacobian throughout the box.
Both enclosures must be outward and refer to the same continuously
differentiable function.

The result certifies one root, excludes all roots or returns a smaller
or unchanged box containing every candidate. The [certificate argument](../krawczyk.md)
explains why an inconclusive result can be a singleton. See the
[tests](../../crates/numkit/tests/real/krawczyk.rs) for a two-variable exponential system refined
to an absolute width below 10⁻¹⁵.

## Integrate analytic functions of a complex polynomial

For a `ComplexBallPolynomial` P and finite `Complex<Decimal>` points a and b,
`P.integral_exp_between(&a, &b, order, p)` encloses the oriented integral
of exp(P(z)) dz from a to b. It uses a midpoint series on a single
straight segment, with a [bound on every omitted term together](EVIDENCE.md#exponential-segment-integrals).
Use order 0 through 64 and a precision supported by the working context.
Both coefficient uncertainty and the omitted terms contribute to the
resulting Cartesian box. If it is too wide, raise the order, increase
precision or split the segment and sum the enclosures.

Use `integral_recip_between` for 1/P and `integral_ln_between` for
the principal logarithm of P. The [analyticity check](EVIDENCE.md#reciprocal-and-logarithm-segment-integrals)
can give `Unresolved` even on a regular segment. For example, the
segment from 1−i to 1+i has a covering disk that reaches zero.
For P(z) = z, splitting at 1 certifies both halves.

For paired integrals with the same arguments, call
`integral_sin_cos_between` (radians) or `integral_sinh_cosh_between`.
Each pair contains the sine integral first and the cosine integral second.
Both include the [errors of both exponential averages](EVIDENCE.md#paired-segment-integrals).
Near cancellation can reduce relative accuracy. Increase precision when
the component intervals widen from rounding.

## Integrate over a box

Use [`cubature::integrate`](CUBATURE.md) to bound a signed integral
over up to eight finite real intervals. Supply a range enclosure on
each complete box. Choose an absolute target for the full width of
the result. Check `cubature::Stop::Target` before relying on that width.

## Read the result

`enclose(3)` promises an inclusive interval of absolute width at most
0.001 for decimal or 0.125 for binary. A large magnitude may need many
more than three significant digits.
The evaluator prefers the requested grid when it can fit the result there.
It may return a singleton or endpoints with extra digits.

With a custom absolute tolerance, use `Accuracy::absolute(tolerance)`
and call `satisfied` on the bounds available from an evaluator. The
tolerance must be finite and nonnegative. It applies to the full width
and zero requires an exact singleton. The width check rounds upward
in the supplied context, so a coarse context can leave the check open
even when the exact width meets the tolerance.

Build [expressions](../../crates/numkit/src/real/mod.rs) from `i32`, `Rational`, `QuadraticSurd`,
finite `Decimal` or `binary::Float` via `try_from`, or the constants π and e. Arithmetic,
`sqrt`, `exp`, `ln`, `sin`, `cos`, `tan`, `sinh`, `cosh` and `tanh` defer
evaluation. Angles use radians.

For `sin`, `cos` and `tan`, the [operation tags](../../crates/numkit/src/real/operation.rs)
recognize π, q × π, π × q and π / q when q is a nonzero rational leaf
and the angle is a multiple of π/2. Use `Real::from` with an `i32` or
a `Rational` to construct such a leaf. A same-radix `Decimal` or
`binary::Float` leaf bypasses this shortcut, even when its value is
an integer. Write the coefficient of π in lowest terms as ±n/d with
n and d positive. The quarter-turn count
±2n/d is integral exactly when d divides 2. For d = 1 the residue
modulo four is twice the signed numerator modulo four. For d = 2 it
is the signed numerator modulo four. For π / q exchange numerator and
denominator first. This uses only the component lengths and low limbs.

The expression still evaluates its argument and charges the operation
before using the residue. An even residue gives zero sine and tangent,
and an odd residue gives zero cosine and a tangent domain error.
Exact zeros round to +0. A zero coefficient uses ordinary arithmetic.

For a single sum or difference of a recognized quarter turn and a nonzero
rational leaf x in either order, the evaluator also checks the cached
enclosure of x. If it lies in [−1/2, 1/2], the [offset reduction](../../crates/numkit/src/real/operation/offset.rs)
uses the ordinary paired series on x. In x − kπ/2 negate k, and in
kπ/2 − x negate the sine of x. With the resulting sine s and cosine c,
the angle addition laws give (s, c), (c, −s), (−s, −c), (−c, s)
for residues 0, 1, 2, 3 respectively. This retains x even when kπ/2 is
too large for the evaluated sum to distinguish its offset. The full angle
still consumes its usual nodes and terms. The series on x needs no
halvings and reuses the cached leaf.

For other angles the series enclose sine and cosine within [−1, 1]
at each doubling. Tangent needs a cosine enclosure excluding zero,
so a possible pole can remain unresolved.
See the [tests](../../crates/numkit/tests/real/quarter_turns.rs).

The [lazy inverses](../../crates/numkit/src/real/inverse_hyperbolic.rs) `asinh`, `acosh` and
`atanh` refine inconclusive domain tests. Inputs provably outside the
domain give `RealError::Domain`. Each call adds one unary node. All
series terms, including logarithm terms, appear in the progress report.
Zero for the odd functions and one for acosh need no series.

For magnitudes t ≤ 1, compute asinh(t) as twice the inverse hyperbolic
tangent of t / (1 + √(1 + t²)). This argument is at most one half,
so the existing odd series applies without subtracting nearby values.
For larger t, use ln(t) + ln(1 + √(1 + (1/t)²)). Compute acosh(x) as
2 asinh(√((x − 1)/2)). For atanh use the odd series through magnitude
one half and ln((1 + t)/(1 − t))/2 above it. Restore the signs of the
odd functions after enclosing the magnitudes.

`atan`, `asin` and `acos` return lazy expressions for the principal angles
in radians. Arctangent uses a reciprocal for large magnitudes. Arcsine
and arccosine include −1 and 1. A point enclosure crossing either domain
boundary needs refinement and may remain unresolved. An enclosure wholly
outside the domain gives `RealError::Domain`.

Clones share work during each evaluation pass. The
[series](../../crates/numkit/src/real/series.rs)
bound their remainders and arithmetic rounds endpoints outward.

## Complex segment integrals

For a finite [`ComplexBallPolynomial`](../../crates/numkit/src/real/complex_polynomial.rs),
`integral_between(&a, &b, p)` encloses the
[line integral](EVIDENCE.md#complex-segment-integrals) of f(z) dz
from a to b. Both endpoints are exact `Complex<Decimal>` points.
The result is a Cartesian complex box rounded outward at the requested
significant digits. Reversing the path negates the integral.

Use `ComplexBallPolynomial::integral_along(&vertices, &pieces, p)`
for [piecewise polynomial paths](EVIDENCE.md#piecewise-polynomial-paths).
Pass up to 64 pieces in path order and one more exact vertex than
pieces. A single vertex gives zero. Reverse both slices to reverse
the integral. A closed path with different pieces can have a nonzero
integral.

## Complex arguments

Import [`ComplexBoxInverseSines`](../../crates/numkit/src/real/complex_inverse_sines.rs)
for `asin_at(p)`, `acos_at(p)`, `asinh_at(p)` and `acosh_at(p)` on
`Complex<Ball<T>>`. These [inverse functions](../complex-boxes.md#inverse-sines-and-cosines)
use the upper limit on real cuts and the right limit on imaginary
cuts. Each returns one box enclosing the entire input image.

Import [`ComplexBoxArgument`](../../crates/numkit/src/real/argument.rs) for angles of a
[Cartesian box](../complex-boxes.md#principal-argument)
`Complex<Ball<T>>` excluding the origin. `arg_at(p)` selects π
on the negative real axis and `arg_lower_at(p)` selects −π. Check
`ArgumentRange::Split` for separate lower and upper angle intervals
when the box reaches both sides of the cut.

Import [`ComplexBoxInverseTangents`](../../crates/numkit/src/real/complex_inverse_tangents.rs)
for `atanh_at(p)` and `atan_at(p)`. These [inverse tangents](../complex-boxes.md#inverse-tangents)
return a single Cartesian box. On a cut they select the upper limit
for the inverse hyperbolic tangent and the right limit for the inverse
tangent, irrespective of the sign of zero.

Import [`ComplexBoxLog`](../../crates/numkit/src/real/complex_log.rs) for `ln_at(p)` and
`ln_lower_at(p)`. The [natural logarithm](../complex-boxes.md#natural-logarithm)
returns one or two Cartesian rectangles. Each side of the cut has
its own real and imaginary bounds.

Import [`ComplexBoxPower`](../../crates/numkit/src/real/complex_power.rs) for `pow_at(&w, p)` and
`pow_lower_at(&w, p)` with an independent complex exponent box.
[Complex powers](../complex-boxes.md#complex-powers) preserve
separate logarithm branches in `PowerRange::Split`. A box containing
zero requires strictly positive real parts for every exponent and
uses a single modulus bound.

## Gaussian error functions

Use `Real::erf` or `Real::erfc` for lazy evaluation. Outside [−8, 8] the
evaluator uses erfc(x) = 2 Φ(−√2 x). For a measured interval or ball
use `RealSet::erf_at(p)` or `RealSet::erfc_at(p)` with positive precision.
Allow room for 72 additional decimal digits or 240 additional binary bits.

For a small tail, evaluate the complement directly through `erfc_at`.
At x = 8 it encloses a value near 1.12243 × 10⁻²⁹. Subtracting the
16-digit interval for erf from one would lose this resolution. For
lazy evaluation at x = 8, use `enclose(40)` on the decimal complement
to request width at most 10⁻⁴⁰. See the
[series proof and Arb checks](EVIDENCE.md#gaussian-error-functions).

For the [measured inverse functions](INVERSE_ERF.md), use
`RealSet::erf_inv_at(p)` on (−1, 1) or `RealSet::erfc_inv_at(p)` on
(0, 2). An input crossing an open endpoint can give a partial image
with an unbounded tail. A finite endpoint away from the center needs
room for 2p + 24 working digits.

### Standard normal probabilities

Use `Real::normal_cdf` for Φ(x) or `Real::normal_sf` for the upper
tail Φ(−x). On a measured interval or ball use `RealSet::normal_cdf_at`
and `RealSet::normal_sf_at` with positive precision and room for working digits.

At x = 40, the upper tail is about 3.65589 × 10⁻³⁵⁰. Subtracting a
16-digit CDF enclosure from one leaves zero as a possible answer.
Use `normal_sf_at` directly for measurements. For lazy points,
choose an absolute width below the tail's scale, as in the
[example](../../crates/numkit/src/real/erf/normal.rs). The
[bounds and reference checks](EVIDENCE.md#standard-normal-probabilities)
cover the transition from the error function to a continued fraction.

### Standard normal and Cauchy densities

Use [`normal_pdf_at(p)` or `cauchy_pdf_at(p)`](DENSITIES.md) over
the whole real line at 1 through 4096 significant digits. Both
include the peak when the measurement contains zero and preserve a
positive upper bound even when the density falls below the grid.

### Log-normal probabilities

[`lognormal_pdf_at`](LOGNORMAL.md#measured-density) encloses the density
at 1 through 256 digits, including a possible interior peak.

For X with ln X normal of mean μ and standard deviation σ > 0, use
[`lognormal_cdf_at` or `lognormal_sf_at`](LOGNORMAL.md) with fixed
decimal parameters and measured x. Both include nonpositive inputs
in the domain. Beyond standardized arguments ±64 they return wider
bounds by monotonicity.

### Weibull probabilities

[`weibull_pdf_at`](WEIBULL.md#measured-density) encloses the density
at 1 through 256 digits and accounts for a possible peak or pole.

[Weibull cumulative and strict survival probabilities](WEIBULL.md)
use fixed positive shape and scale. The implementation evaluates
`weibull_cdf_at` and `weibull_sf_at` with bounds on the log of the
cumulative hazard and a positive series for a small CDF.

### Standard normal quantiles

Use `Real::normal_inv` for Φ⁻¹(p) and `Real::normal_isf` for the
upper-tail quantile. Supply the small probability directly. For example,
`DecimalReal::try_from(Decimal::new(1, 350))?.normal_isf()` denotes about
40.0324. Both require 0 < p < 1. At 1/2
both return an exact zero. If a probability enclosure crosses a boundary,
refinement may be needed to prove that it is in range.

For measurements, `RealSet::normal_inv_at` and `RealSet::normal_isf_at`
require positive precision and room for working digits. A set wholly outside (0, 1)
gives `SetImage::Undefined`. A set touching 0 or 1 from inside the
domain exceeds the supported quantile range. Bounds are rounded outward
and can span several grid units. See the
[bracketing argument and Arb checks](EVIDENCE.md#standard-normal-quantiles).

## Beta probabilities for measurements

For positive integer shapes with a + b − 1 ≤ 64, use
`RealSet::regularized_beta_at(a, b, precision)` for the lower probability
and `regularized_beta_complement_at` for the upper probability. Both use
[directed finite sums](BETA.md) over the original measurement in [0, 1].

## Inspect one precision pass

`Real::bounds_with(&cx)` evaluates each reachable node at most once.
A finite-precision context supplies the precision for that pass in decimal
digits or binary bits. The evaluator uses the full working exponent
range at that precision and projects its result outward into the
requested exponent range. The caller's flags and traps are unchanged.
An unlimited context requests exact arithmetic, so even a repeating
quotient can give an arithmetic error.

```rust
use numkit::{Context, Decimal, real::DecimalReal};

let x = DecimalReal::from(2).sqrt();
let y = DecimalReal::from(2).sqrt();
let gap = x - y;
let coarse = gap.bounds_with(&Context::new(1)?)?;
assert!(coarse.contains_zero() && !coarse.is_singleton());
let fine = gap.bounds_with(&Context::new(16)?)?;
assert!(fine.is_singleton() && fine.contains(Decimal::ZERO));
# Ok::<(), Box<dyn std::error::Error>>(())
```

To compare a and b, inspect the bounds of a − b. Strictly positive
or negative bounds prove the order. A singleton zero proves equality.
A wider interval containing zero leaves the question open. The same
[algebraic zero test](SEPARATION.md) and shared-expression identities
apply as in adaptive evaluation. A domain condition that cannot be
decided in this pass gives `RealError::Unresolved`.

A halving or logarithm reduction that makes no progress gives
`RealError::Unresolved`. The kernels retain their work and argument
restrictions. The [tests](../../crates/numkit/tests/real/bounds.rs)
compare the result against an evaluator configured for one pass in both
radices.

## Certify a rounded result

Run the [balance example](../../crates/numkit/examples/balance.rs) from the workspace root.

```sh
cargo run --locked --features real --example balance
```

The expression is 100 × exp(1/20), with an exact rational rate. At three
significant digits the evaluator gets [104, 107] and the cent remains
undecided. It reuses that work at 128 digits. Both endpoints now round
to **105.13**. The example uses `try_round_to` to inspect each pass.
Use `round_to::<Fixed64<2>>(Rounding::HalfEven)?` for the same answer
without managing the passes.

Use [the decision methods](../../crates/numkit/src/real/decision.rs) for fixed scales, Numeric,
BID and DPD words or a context matching the endpoint radix. They require agreement on zero
sign as well as value. The lower endpoint supplies the output quantum.
Agreement alone cannot establish exactness, tininess or final status flags.
A destination context keeps its existing flags and traps.

A shared expression minus itself gives zero once its domain is established.
Two square roots of the same input reuse the radicand after checking the
square root domain. For example, squaring the square root of −1 still
gives `RealError::Domain`. Shared nodes and equal leaves count as the same input.
Matching rounded enclosures alone cannot establish equality. For
`x.ln().exp()` the evaluator must establish strict positivity of x, even
when no logarithm series is needed. Other uses of the logarithm still
evaluate it. The evaluator can also prove cancellation of rational
multiples of logarithms by splitting their bases into coprime factors
after establishing the logarithms' domains. A [separation bound](SEPARATION.md)
can prove equality of independently constructed algebraic expressions,
including nth roots. For context rounding, the same proof can settle a
nonzero destination grid point or rounding midpoint even if the ordinary
enclosure straddles it. Recognized multiples of π/2 also have exact
trigonometric rules, including tangent poles.

For the point expression √(1 + x) − 1, the evaluator checks the original
square root domain and intersects the subtraction enclosure with a
directed enclosure of x / (√(1 + x) + 1). It uses the original x, so a
small displacement survives even when the rounded sum has an endpoint
equal to one. The [matched-width experiment](REFINEMENT-COST.md) checks
the resulting bounds in both radices.

Exact zero rounds to +0, including after cancellation. On the negative x
axis, `atan2(0, x)` gives +π. A negative nonzero value can still underflow
to −0. Endpoint arithmetic and measured sets retain their signed zeros.

`round_with(&cx)?` and `round_to::<D>(mode)?` return the value directly.
`sign()?` and `compare(&other)?` return a proved `Ordering`. `Real`
provides these methods in place of `PartialEq` and `PartialOrd`.

### When refinement may keep running

Exact equality, a rounding boundary or a domain condition can remain
inconclusive as the bounds narrow. This can occur in expressions mixing
`exp`, `ln`, π and trigonometric functions. The termination proof for
[Richardson's general zero test](https://cs.nyu.edu/~exact/pap/rootBounds/richardson/richardsonSimplified95.pdf)
for elementary constants depends on Schanuel's conjecture, which remains
open. Numkit uses the exact rules above and directed enclosures.

`sign`, `compare` and the rounding methods keep refining until they can
certify the result or encounter an error. `enclose` can also keep
refining if the expression's domain remains open. Refinement can
exhaust memory or reach a representation limit. Use `bounds_with` for
one precision pass or an evaluator to stop after chosen passes or work
slices. A `try_*` inspection returning `Ok(None)` leaves the decision open.

### Reuse an expression

```rust
use numkit::{Context, Fixed64, Rounding, real::DecimalReal};

let x = DecimalReal::from(2).sqrt();
let mut e = x.evaluator();
e.step()?;
assert!(e.bounds().is_some());
assert_eq!(e.try_round_to::<Fixed64<2>>(Rounding::HalfEven)?.map(|v| v.raw()), Some(141));
assert!(e.try_round_with(&Context::new(34)?)?.is_none());
e.refine_with(&Context::new(48)?)?;
assert_eq!(e.try_round_with(&Context::new(34)?)?, Some(x.round_with(&Context::new(34)?)?));
# Ok::<(), Box<dyn std::error::Error>>(())
```

`step()` starts at 16 significant digits or bits. When a sum, difference
or square root is still wide, it can increase precision on the branches
contributing most of the width. Shared nodes combine requests before
evaluation, and dependent parents refresh even when their own working
precision stays the same. Inconclusive estimates or stalled progress
lead back to uniform doubling. Outward bounds still determine every
answer.

`refine_with` reads only the precision and requests one uniform pass. It
reuses existing work when the requested precision is at or below that of
the last completed uniform pass.
For each node, the evaluator keeps exact results, intersects successive
enclosures and reuses algebraic proof metadata. Inspection never starts a
pass. A missing bound or decision means the current information is
insufficient. A proven failure clears the bounds and propagates through
subsequent calls. Pause between passes or use
[`step_with_budget`](#pause-within-a-pass) to pause within a pass. Drop the
evaluator to stop.
To reuse a comparison, evaluate `(&x - &y).evaluator()` and inspect its sign.

### Exact cancellation of logarithms

The [zero test](../../crates/numkit/src/real/logarithms.rs) proves
identities such as `ln(1 + 2) − ln(3) = 0`. After checking the domains,
the evaluator reconstructs arithmetic log arguments from rational
leaves and exact subexpressions. Shared operands are cached during the
proof. Reconstructed fractions are bounded by the working precision so
repeated squaring cannot double the bit length at every node. If an
operand cannot be reconstructed, the ordinary enclosure stays in force.

The proof propagates rational weights through sums, differences,
negations and scalings by rational leaves, skipping subexpressions
already enclosed at exact zero. It visits parents before their children,
so uses of a shared node at the same radix scale contribute to its weight
before expansion. Visits are bounded by the number of enclosed nodes plus
the working precision. If different scales would take more visits, the
evaluator keeps its ordinary enclosure. A logarithm of a ratio
contributes opposite weights for the numerator and denominator.
For integer bases u and v with
common divisor g > 1, weights a and b become weights a, b and a+b on
u/g, v/g and g, respectively. Each split decreases the product of the
unweighted bases. Once all bases are pairwise coprime, the sum is zero
exactly when all remaining weights vanish. The proof never forms the
powers, and it keeps radix exponents separate from the stored coefficients.

### Migrating from the experimental work limits

| Previous call | Replacement |
| --- | --- |
| `x.round_with(&cx, limit)?.value` | `x.round_with(&cx)?` |
| `x.round_to::<D>(mode, limit)?.value` | `x.round_to::<D>(mode)?` |
| `x.sign(limit)?.value` or `x.compare(&y, limit)?.value` | `x.sign()?` or `x.compare(&y)?` |
| `x.enclose_with_limit(d, limit)` | `x.enclose(d)` for automatic refinement, or inspect `e.bounds()` after each pass |
| `evaluate`, `evaluate_with_reductions` or `decide_*` | Keep one evaluator and inspect `e.bounds()` or a `try_*` method |
| `Accuracy::relative` or `Accuracy::mixed` | Choose a finite, nonnegative absolute tolerance and use `Accuracy::absolute` |
| `Evaluator::progress()` | Check `step_with_budget` for pass completion and `bounds()` for the latest certified enclosure |

The old limit arguments and entry points have been removed from the
public API. `Evaluator::progress` still reports work already done, and
`Accuracy::satisfied` still checks caller-supplied absolute and relative
width goals against a certified enclosure.

For a strict working precision ceiling, call `refine_with` on a sequence
of contexts up to that precision. If the probe still returns `None`,
the answer is open. A precision ceiling cannot bound time or memory.
For a single pass use `x.bounds_with(&cx)`. Unlike `enclose(d)`, this
sets significant working precision and makes no absolute width promise.

### Powers and roots

| Expression | Domain |
| --- | --- |
| `x.powi(m)` | Signed integer exponent. Zero needs a positive exponent. |
| `x.nth_root(n)` | Positive degree. Negative inputs require odd degree. |
| `x.pow_ratio(m,n)` | Reduce the fraction first. The denominator must be nonzero and odd for a negative base. Zero needs a positive exponent. |
| `x.pow(y)` | Strictly positive base, including when the exponent happens to be integral. |

`x.log(base)` requires two positive values and a base other than one.
Construction uses local identities only when they preserve the domain.
Arithmetic, factor comparisons and separation proofs run during evaluation.

## Count complex roots in a rectangle

For a `ComplexBallPolynomial`, call
`count_roots_in_rectangle_at(&real, &imag, max_splits, p)` with two
nondegenerate coordinate intervals. A [winding count](EVIDENCE.md#rectangular-winding-counts)
of `Some(k)` certifies k roots with multiplicity inside, and no
boundary roots, for every allowed coefficient choice. The budget of
0 through 1,024 bisections is shared by all edges. `None` makes no
claim about the count or the boundary. Try a different rectangle,
more splits or higher precision.

At degree eight and above, the test can also enclose variation around
the center of each edge piece. On the square [−1,1]², 508 splits
suffice for z⁶⁴ at 20 digits. The same budget covers both tests.

## Count complex roots in a disk

For [fixed-center refinement](EVIDENCE.md#fixed-center-disk-refinement),
call `refine_root_disk_at(&center, &radius, budget, p)` with up to
64 halvings. The report retains the last positive radius certified
to contain the same roots with the same multiplicities. A rejected
trial records the stopping reason. An inconclusive initial circle
gives `None`.

For a finite complex polynomial, call
`count_roots_in_disk_at(&center, &radius, p)` with an exact
`Complex<Decimal>` center and a positive finite decimal radius.
The [dominance test](EVIDENCE.md#complex-disk-root-counts) returns
`Some(k)` only when every allowed coefficient choice gives k roots
counted with multiplicity in the open disk and no boundary roots.
A second test, `count_roots_with_graeffe_at(&center, &radius, steps, p)`,
allows [root squaring](EVIDENCE.md#graeffe-root-squaring) when the direct
test is inconclusive. Supply 0 through 8 steps. For both methods,
`Some(0)` excludes all roots from the closed disk. `None` leaves both
the count and the boundary undecided. Try higher precision or a
different circle, retaining the original coefficients.

To check [isolated root clusters](EVIDENCE.md#natural-root-clusters),
pass up to 64 `(center, radius)` pairs to
`certify_root_clusters_at(&disks, p)`. A positive `cluster_size(i)`
certifies that many roots, counting multiplicity, and a root-free
closed annulus from the radius through three times the radius.
Use `cover()` for the original counts, `expanded_disks()` for the
outer radii and counts, and `is_complete()` for a full cover by
isolated clusters. A certified empty disk contributes no cluster.

To check a proposed cover of all roots, pass up to 64 exact
`(center, radius)` pairs to `certify_root_cover_at(&disks, p)`.
The [report](EVIDENCE.md#complete-complex-root-covers) retains
individual counts in order, flags certified pairwise disjointness
and separately flags complete coverage. A disk with count zero
still participates in the disjointness check. Only a complete
cover accounts for every root of every polynomial in the family.

When you have approximate centers and expect only simple roots, pass one
center per root to `certify_simple_roots_at(&centers, max_halvings, p)`.
On success, keep each positive radius with its original center. The
[automatic search](EVIDENCE.md#simple-root-disks-from-approximate-centers)
certifies that each disk contains one simple root and the disks cover all
roots. A result of `None` leaves the candidates unverified. At most eight
halvings are allowed per center.

For rougher estimates, try
`correct_simple_roots_at(&centers, max_steps, max_halvings, p)`. It checks
the original candidates and can try up to eight [Newton sweeps](EVIDENCE.md#newton-corrections-for-complex-root-candidates).
A successful vector contains the final centers and their certified radii.
Keep both values from each pair. Only a complete cover of simple roots
can succeed.

## Certify a scalar root

Use [`interval_newton`](../../crates/numkit/src/real/newton.rs) on a closed decimal interval with
a continuously differentiable function. Supply two callbacks covering
the entire range of the function and its derivative on each requested
subinterval, including singletons. Each callback gets a fresh decimal
context at the chosen precision. The caller must ensure these are valid
enclosures for the same function. An invalid callback can give a false
certificate.

The [root tests](../../crates/numkit/tests/real/newton.rs) solve cos(x) − x on [0, 1] using
`RealSet::cos_at` and `RealSet::sin_at` followed by outward interval
arithmetic. The derivative enclosure must exclude zero for a Newton
division. The solver performs at most two function calls and one
derivative call per step. It uses fixed precision and no subdivision.

Check both fields of the report. `NewtonOutcome::Certified(bounds)`
proves exactly one root in the original domain, `Excluded` proves none,
and `Unresolved(bounds)` retains all candidates without asserting that
any exist. Only `NewtonStop::Tolerance` guarantees the requested width
around a unique root. For example, the first step can already prove
uniqueness without yet meeting the width goal. A later precision stall
or step limit preserves that certificate.

## Bound a global minimum

Use [`global::minimize`](GLOBAL.md) on a closed box with up to eight
coordinates. Supply both range and pointwise enclosures. The report
keeps a feasible point, its value bounds, a global lower bound and
the remaining absolute objective gap, including on early stops.

## Enclose all complex polynomial roots

Call `ComplexBallPolynomial::root_radius_at(&center, p)` with an exact
finite `Complex<Decimal>` center. A [certified radius](EVIDENCE.md#complex-root-radii)
places every root of every allowed polynomial strictly inside the
disk. The common degree follows from the normalized coefficient count.
A zero polynomial or an uncertified leading coefficient gives `None`.
Choosing a center near a cluster can give a much smaller disk.

## Handle an unsuccessful evaluation

| `RealError` | What to check |
| --- | --- |
| `Domain` | The evaluator established an invalid input, such as a negative square root. |
| `Unresolved` | The last interval was too wide or a domain test remained inconclusive. A denominator may still straddle zero. |
| `Limit` | Check endpoint representation, requested precision and any function-specific work or argument limits. |
| `Arithmetic` | Inspect the underlying `ConversionError`. |

Point evaluation has no default digit, depth, term or reduction budget.
The endpoint format, available storage and individual kernel domains still
apply. A single pass can be inconclusive after provisional overflow or
stalled argument reduction. See the [boundary tests](../../crates/numkit/tests/real/review_regressions.rs).
Independent measured-set and solver policies are documented separately.
Within one precision pass, the evaluator computes π once for all explicit
`Real::pi()` nodes. A binary operation such as `x.clone().sin() - x.cos()`
can also use one paired series. Both operands must still need evaluation
and share the same input node. The same rule applies to `sinh` and
`cosh`. Independently constructed inputs use separate series.

### Pause within a pass

Uncached node evaluations, reductions, series terms and directed power
steps consume work units. Call `step_with_budget(units)` to advance one
pass. `Ok(true)` means the pass finished, and `Ok(false)` means the next
charged step would exceed the slice. A zero-unit call performs no charged
work. A finite pass finishes even when each slice supplies only one unit.
Unbounded `step()` can also finish a paused pass. A completed pass may still
leave a domain or rounding decision open.

A pause retains completed nodes, previously certified bounds and the private
state of the traversal and active kernels. The extra storage holds pending
node visits and live local values such as reduced arguments, term indices,
outward sums and a power's accumulator. It grows with traversal depth and
the sizes of those values. The evaluator releases this state on completion
or drop. A request at the active precision finishes the paused pass before
any remaining uniform work. Starting a uniform pass at a different
precision releases the old kernel state and retains certified nodes and
bounds. Scratch arithmetic flags stay in the working context.

Each charged operation may include indivisible integer arithmetic. The work
budget gives no wall-clock guarantee. The
[public API tests](../../crates/numkit/tests/real_absolute.rs) compare
sliced and uninterrupted passes with exact rational references in both
radices. See the [release probe](REFINEMENT-COST.md#cooperative-passes)
for timings and retained storage.


See [enclosure evidence](EVIDENCE.md) for independent Arb bounds,
rounding examples, coverage limits and a reproducible cost report.
See [rounding witnesses](WITNESS.md) for independently checkable
records of individual rounding decisions.
