# Choosing a numerical guarantee

## Decimal scalar operations

`Context` records conditions on the destination. Each operation has its
own domain, special values and rounding rule. For ordinary arithmetic,
use a fused operation when the expression must round only once.
Successive calls can accumulate rounding error.

| Operation | Rule |
| --- | --- |
| `sqrt`, `exp`, `ln`, `log10` | General Decimal Arithmetic nearest, ties to even. Use `sqrt_round` or the corresponding directed `*_certified` method for another mode. |
| `pow`, `powi`, `pow_ratio`, `nth_root`, `recip_nth_root`, `cbrt` | Context rounding. Exact root tests handle representable values and midpoint cases. Decimal `pow` has its own fractional-power flags. |
| Shifted and scaled exponentials and logarithms, arbitrary-base logs, hyperbolic and circular functions and their inverses | Context rounding. Ordinary decimal methods use the same directed kernels as the certification APIs. |
| [Gaussian functions](normal.md), [gamma, signed log-gamma and digamma](gamma.md), [regularized incomplete gamma](incomplete-gamma.md), and [regularized incomplete beta](beta.md) | Context rounding. Special values and exact shortcuts precede directed refinement. |

The `*_certified` names remain available for existing callers. Some have
different exact-context and special-value rules. Explicit Gaussian working
budgets still apply when requested. An unresolved certificate never justifies
choosing the nearer-looking endpoint.

## Lazy expressions and numerical algorithms

A [Real](../real/README.md) denotes a point and rounds only when asked.
A successful scalar decision proves the value. It does not set arithmetic
status flags on the caller's context. General equality may never settle.
Use a resumable evaluator when the caller needs control between passes.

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
