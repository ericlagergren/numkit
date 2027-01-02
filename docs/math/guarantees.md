# Choosing a numerical guarantee

## Decimal scalar operations

`Context` records conditions on the destination. Each operation has its
own domain, special values and rounding rule. For ordinary arithmetic,
use a fused operation when the expression must round only once.
Successive calls can accumulate rounding error.

| Operation | Rule |
| --- | --- |
| `sqrt`, `exp`, `ln`, `log10`, `e` | Nearest, ties to even. Use `sqrt_round` or the corresponding directed `*_certified` method for another mode. For Euler's number, call `exp_certified(&Decimal::ONE)`. |
| `pow`, `powi`, `pow_ratio`, `nth_root`, `recip_nth_root`, `cbrt` | Context rounding. Exact root tests handle representable values and midpoint cases. Decimal `pow` has its own fractional-power flags. |
| Shifted and scaled exponentials and logarithms, arbitrary-base logs, hyperbolic, radian and half-turn trigonometric functions and their inverses | Context rounding. Ordinary decimal methods use the same directed kernels as the certification APIs. |
| [Full-turn unit functions](half-turn.md#specifying-the-units-of-a-full-turn), [composite complex functions](complex-decimal.md#intermediate-precision) | Staged rounding. Intermediate error can carry into the final result in any rounding mode. |
| [Gaussian functions](normal.md), [gamma, signed log-gamma and digamma](gamma.md), [regularized incomplete gamma](incomplete-gamma.md), and [regularized incomplete beta](beta.md) | Context rounding. Special values and exact shortcuts precede directed refinement. |

The `*_certified` methods have their own exact-context and special-value
rules. General decimal refinement uses the context's precision capacity
and available storage. Some kernels have additional limits, including
[Gaussian inverse seed width](certified-gaussian-inverse.md#workspace-and-refinement)
and the domains and recurrence budgets in the special-function guides.
An unresolved certificate signals `INSUFFICIENT_STORAGE`.

## Lazy expressions and numerical algorithms

A [Real](../real/README.md) denotes a point and rounds only when asked.
A successful scalar decision proves its rounded value. Decisions use
the caller's context settings without updating its arithmetic status.
General equality may stay unresolved. Use a resumable evaluator to pause
at checkpoints within a pass.

Binary scalar elementary functions use directed bounds or analytic
shortcuts. Fixed formats and other special functions have their own
contracts. Rounding a transformed input before a call can introduce
error. See the [rounding audit](rounding-audit.md) for coverage and
remaining limits.

Regularized incomplete gamma and beta use bounded tails and verify
inverse proposals. Both gamma tails at shape one use certified
exponential bounds. See [Shape one](incomplete-gamma.md#shape-one).

Regression, integration, optimization and statistical estimation keep
their own residual, enclosure, convergence or estimation contracts.
A stopping tolerance by itself gives no last-digit guarantee.
