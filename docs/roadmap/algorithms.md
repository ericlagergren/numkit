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

[Ordinary annuities](../math/annuities.md) use equal payments at the end
of each period. For [cash flows](../math/cash-flows.md), `Context::npv`
takes the first payment at time zero. `Decimal::irr` searches a supplied
rate bracket. Several sign changes can yield several returns. Inspect
the stopping reason and use separate brackets to isolate different rates.

## A2 · Order statistics and regression

[Median and quantiles](../../SUPPORT.md#median-and-quantiles) default to
Hyndman–Fan type 7. [Tests](../../crates/numkit/tests/quantiles.rs) compare
types 1–9 with exact sorted ranks in all ten rounding modes. Selection partitions
caller-owned storage. Bounded formats need no allocation.

**Proposed.** Extend [centered statistics](../../SUPPORT.md#centered-statistics)
beyond variance, standard deviation and covariance.

- **Correlation and linear regression.** Derive both from the exact state
  in `ExactRegression`, which shares the sparse covariance implementation.
  [Slope and intercept](../../SUPPORT.md#linear-regression) round independently
  from exact ratios. [Pearson correlation](../../SUPPORT.md#pearson-correlation)
  also rounds once. Zero variance in either column gives `DivisionByZero`
  for correlation.
- **Skewness and kurtosis.** Extend the exact state to third and fourth
  moments. Bound the extra carry bits and storage first. State the
  population and sample corrections and whether kurtosis is excess.

Check permutations, partitions and merges against Python `Fraction`.
Include ties, constant columns, two-point samples and distant exponents.

## A3 · Dual and complex functions

**Proposed.** [`Dual` and `Complex`](../../crates/numkit/src/pairs.rs) provide
`exp`, `ln`, `sqrt`, `sin` and `cos`. Add tangent, powers, inverse
trigonometric and hyperbolic functions to both.

For `Complex`, fix the principal branch and the side chosen by a signed
zero on each cut. For `Dual`, specify the derivative at endpoints such as
`asin(1)` and for a zero base. Second derivatives and several independent
variables need separate types, since `Dual` carries one first derivative.

Compare values with Arb and derivatives with their closed forms. Test both
sides of every branch cut, cancellation near zeros and overflow in an
intermediate that the final result avoids.
