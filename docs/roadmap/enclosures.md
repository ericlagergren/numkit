# Enclosures and numerical guarantees

[Roadmap](README.md) · [Interval behavior](../../SUPPORT.md#closed-intervals) · [Proof boundaries](../../proofs/README.md)

## Unique rounding

**Available.** For example, every value in [0.333, 0.334] rounds half-even
to 0.33 at scale two. Extending the upper endpoint to 0.335 makes the
answer uncertain. [`try_round_to`](../../crates/numkit/src/interval.rs) compares the two
rounded values and their zero signs. It takes the result exponent from
the lower endpoint. Agreement alone says nothing about exactness or the
preferred exponent of the unknown value.

[Tests](../../crates/numkit/tests/interval_round.rs) cover ten modes, signed zeros,
ties, range boundaries, magnitude and mignitude. Before allowing a
runtime-scale destination, show that rounding stays monotone through
each coefficient limit.

## N1–N4 · Representations

| Step | Status | Contract and checks |
| --- | --- | --- |
| N1 · Subdivision | Available | [Midpoint, radius and bisection](../../crates/numkit/tests/interval_subdivision.rs) use bounded storage. The outward radius can overflow even when the midpoint fits. Return children only if both shrink. |
| N2 · Decimal endpoints | Available with `alloc` | [Directed arithmetic](../../crates/numkit/tests/enclosures.rs) uses the caller's precision and exponent limits. Check exact rational containment, square inequalities, clamping, subnormals, large exponent gaps and flags. `try_round_with(&target)` checks for agreement on a finite rounded value and its sign without changing the target flags. [Tests](../../crates/numkit/tests/interval_context.rs) cover all ten rounding modes. |
| N3 · Extended intervals | Available | [Extended intervals](../../SUPPORT.md#extended-intervals) distinguish empty, unbounded and ill-formed intervals. The tested subset includes decorations, set relations, hulls, intersections, negation, sums, differences, split division across zero and partial-domain square roots. |
| N4 · Balls | Available | [`Ball`](../../crates/numkit/src/ball.rs) includes midpoint rounding error in its radius. Check containment through both conversions, cancellation, intervals spanning zero and narrow balls at large exponents. `contains` compares points exactly without rounding the endpoints. `relative_accuracy_digits` counts full decimal orders between the center magnitude and radius, returning `None` for an exact point. |

## Accuracy contract for N5 and N6

Choose the operation by its documented guarantee. Guarded approximations
and certified results have different contracts.

| Promise | Required evidence |
| --- | --- |
| Enclosing | The exact result lies between the lower and upper bounds. |
| Faithful | The result is exact or one of the two adjacent representable values bracketing it. |
| Correctly rounded | The result is the one selected by the requested rounding mode, including ties. |

With `alloc`, N5 provides [`Context::exp_certified`](../math/certified-exp.md),
[`exp_m1_certified`](../math/certified-expm1.md),
[`ln_certified` and `log10_certified`](../math/certified-log.md)
and [`ln_1p_certified`](../math/certified-log.md#logarithm-of-one-plus-x).
The caller can limit the work. Check exhaustion, exactness, tininess,
flags and traps separately from the rounded value.
See [decimal constants](../math/constants.md) for the corresponding bounds on γ, G, ζ(3), φ and multiples of π.

N6 covers [native powers and arbitrary-base logarithms](decimal.md#d2--native-power-and-logarithm-conditions).
Bounded floating-point intervals and balls have `try_exp`, `try_ln`,
circular and hyperbolic functions and their inverses. The
[ball tests](../../crates/numkit/tests/ball_functions.rs) cover recentering,
poles and signed zeros on the negative real axis.
For `Interval<Decimal>` and `Ball<Decimal>`, use `exp_with` and `ln_with`.
See [interval trigonometry](../interval-trig.md) and
[inverse functions](../interval-inverse.md) for extrema and poles.
The [reference](../../SUPPORT.md#directed-elementary-functions) lists
the individual rounding guarantees.

The [exp(1) series comparison](../math/exp-series.md) measures time,
peak heap bytes and achieved accuracy at six precisions using one
remainder bound for sequential summation and binary splitting.

## N7 · Roots and quadrature

[Polynomial bisection](../../crates/numkit/src/roots.rs) returns a sign bracket
and stopping reason. [Root isolation](../../crates/numkit/tests/isolation.rs)
uses `isolate_roots` to separate simple roots. Multiple roots and exhausted
subdivision can leave uncertain regions.

With `alloc`, [Clenshaw–Curtis quadrature](../math/clenshaw-curtis.md)
samples both endpoints and reuses each earlier sample on a finer
Chebyshev grid. The stopping test is heuristic. The
[aliasing test](../../crates/numkit/tests/clenshaw_curtis.rs) shows
how three grids can agree on the wrong result.

[Sample integration](../../crates/numkit/tests/quadrature.rs) rounds a
weighted expression. [Adaptive integration](../../crates/numkit/tests/adaptive.rs)
uses `integrate_range` with a caller-supplied enclosure of the integrand
over each subinterval. A valid bound on the integral depends on this
enclosure covering the full range between sample points.

With `alloc`, [`GaussLegendre`](../math/gauss-legendre.md) builds a
fixed-order rule once for repeated calls on finite intervals. It visits
1 through 128 interior nodes and accumulates computed weighted products
exactly. The final value is a numerical estimate without an error bound.

## Additional math packages

The linked packages document domains, formats, resource limits and
accuracy per function. The last row remains proposed.

| Family | Scope | Critical cases |
| --- | --- | --- |
| [Dirichlet beta](../math/dirichlet-beta.md) | Nonprincipal character modulo four on positive real arguments and selected integers | Tiny and large arguments, Euler numbers and rounding midpoints |
| [Roots](../math/roots.md) | nth roots, reciprocal root and rational powers using exact perfect-power detection | Negative odd roots, even-root domain, zero and ties |
| [Weierstrass ℘](../math/weierstrass-p.md) | Real arguments near the double pole and real invariants | Pole limits, zero discriminant and cancellation of the leading corrections |
| [Logs and exponentials](../math/stable-logs.md) | `log2p1`, `log10p1`, `exp2m1`, `exp10`, `exp10m1` and `logaddexp` | Tiny arguments, separated operands, cancellation and overflow |
| [Sine and cosine integrals](../math/trig-integrals.md) | Decimal Si and positive-argument Ci through magnitude 128 | Logarithmic singularity, cancellation near zeros and tiny arguments |
| [Trigonometry](../math/half-turn.md) | `tan_pi`, inverse half-turn calls and normalized sinc | Integers, half-integers, quadrants, signed zeros and large arguments |
| [Fresnel integrals](../math/fresnel.md) | Normalized C and S for decimal arguments through magnitude 16 | Cancellation, signed zeros and tiny cubic terms |
| [Discrete functions](../math/discrete.md) and [means](../math/means.md) | Factorial, binomial, Fibonacci, harmonic and Bernoulli values, geometric, harmonic and arithmetic-geometric means | Size limits, first Bernoulli sign, scale invariance and intermediate overflow |
| [Incomplete elliptic integrals](../math/elliptic-incomplete.md) | Legendre F, E and Π for amplitudes up to one radian in magnitude | Negative parameters, tiny amplitudes and cancellation of the cubic term |
| [Gamma](../math/log-gamma.md) and [probability](../math/normal.md) | Signed log-gamma, [digamma](../math/digamma.md), [incomplete gamma](../math/incomplete-gamma.md) and [beta](../math/beta.md), inverse erf and erfc, normal CDF and inverse | Reflection, poles, tail probabilities and endpoints |
| [Jacobi elliptic functions](../math/jacobi-elliptic.md) | Real sn, cn and dn with parameter between zero and one | Sign changes near zeros, limiting parameters and tiny corrections |
| Other functions | Separate designs for zeta, Bessel, exponential integral, Airy and Lambert W | Use Arb around branch points, zeros, singularities and asymptotic transitions |
