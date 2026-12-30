# Algorithms and applications

[Roadmap](README.md) · [Current reductions](../../SUPPORT.md#finite-slice-reductions) · [Composite types](../../SUPPORT.md#composite-types)

These notes cover calculations built on the scalar kernels. Special
functions stay with the [additional math packages](enclosures.md#additional-math-packages).

## A1 · Compound growth and cash flows

[Nominal and effective rates](../math/rates.md) use exact powers and
directed nth roots for equal compounding periods.

**Available with `alloc`.** [Compound growth](../math/compound.md) uses
`Context::compound` for (1 + x)ⁿ and `compound_m1` for (1 + x)ⁿ − 1.
Both start from the rate itself. The [loan example](../../crates/numkit/examples/loan.rs)
rounds each month's interest separately, which can change the total.

[Annuities](../math/annuities.md) use equal payments at the end of each
period or, for annuities due, at the start.
For [cash flows](../math/cash-flows.md), `Context::npv`
takes the first payment at time zero. `Decimal::irr` searches a supplied
rate bracket. Several sign changes can yield several returns. Inspect
the stopping reason and use separate brackets to isolate different rates.

For [payments on irregular dates](../math/dated-flows.md), `Context::xnpv`
and `Decimal::xirr` take dates and a [day count](../math/day-counts.md).
Business-day calendars, coupon schedules and bond pricing are out of scope.

## A2 · Order statistics and regression

[Median and quantiles](../../SUPPORT.md#median-and-quantiles) default to
Hyndman–Fan type 7. [Tests](../../crates/numkit/tests/quantiles.rs) compare
types 1–9 with exact sorted ranks in all ten rounding modes. Selection partitions
caller-owned storage. Bounded formats need no allocation.

**Available.** `ExactRegression` derives [slope and intercept](../../SUPPORT.md#linear-regression)
and [Pearson correlation](../../SUPPORT.md#pearson-correlation) from exact
sums. Each result rounds once. Correlation requires nonzero variance in
both columns.

With `alloc`, [Spearman’s ρ and Kendall’s τ-b](../../SUPPORT.md#rank-correlation)
return exact quadratic surds. [Tests](../../crates/numkit/tests/rank.rs)
compare both with direct pair counts on every pair of ternary samples
through four observations.

`ExactHigherMoments` accumulates [third and fourth central moments](../../SUPPORT.md#higher-central-moments).
[Skewness and excess kurtosis](../../SUPPORT.md#skewness-and-excess-kurtosis)
support population and corrected sample results. The sample corrections
require at least three and four observations respectively. The
[reference tests](../../crates/numkit/tests/standardized_moments.rs)
exercise partitions, merges and directed rounding.

With `alloc`, [`RationalVariance` and `RationalRegression`](../../SUPPORT.md#rational-and-decimal-statistics)
accept decimal and rational observations. They merge exact partitions
and expose means, variances, standard deviations, covariance, slope,
intercept and Pearson correlation. [Tests](../../crates/numkit/tests/rational_moments.rs)
cover cancellation, component growth and the full observation count.

**Proposed.** Extend weighted statistics and quantile conventions. Check
ties, constant columns and partition order against exact fractions.

## A3 · Dual and complex functions

**Available.** [`Dual` and `Complex`](../../crates/numkit/src/pairs.rs) provide
`exp`, `ln`, `sqrt`, `sin` and `cos`. `Dual` also supports tangent,
arcsine, arccosine and arctangent. [Derivative tests](../../crates/numkit/tests/dual_trig.rs)
cover poles, singular endpoints and large magnitudes. Derivatives use
scalar rounding at each step.

**Proposed.** Extend powers and hyperbolic functions on both types.
Add complex tangent and inverse trigonometry with explicit branch cuts
and signed-zero rules. Specify derivatives of powers at zero. Use separate
types for multiple independent variables and second derivatives.

Compare values with Arb and derivatives with their closed forms. Test both
sides of every branch cut, cancellation near zeros and overflow in an
intermediate that the final result avoids.
