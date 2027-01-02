# Real polylogarithms over measurements

`x.polylog_at(s, p)` encloses the real Liₛ over an interval or ball.
For |x| < 1 the defining series sums xᵏ/kˢ over integers k ≥ 1.
For example, on [0, 1] order one has the partial image [0, +∞),
while order two is defined throughout and gives [0, π²/6] before
outward rounding.

| Integer order s | Real inputs | Supported lower end |
| --- | --- | --- |
| 1 | x < 1 | Any finite x within arithmetic limits |
| 2 | x ≤ 1 | Any finite x within arithmetic limits |
| 3 through 64 | x ≤ 1 | x ≥ −1 |

Arguments above one cross the branch cut. A measurement with no
valid argument gives `Undefined`, and an empty measurement gives
`Empty`. With both valid and invalid arguments the result is partial.
At order one the limit at one from below is +∞, yielding
`Partial(AtLeast(lower))`. Higher orders include the finite value
Liₛ(1) = ζ(s), giving `Partial(Bounded(range))` when the measurement
extends above one. At these orders [1, 2] has just one valid input.

## Directed endpoints

Li₁(x) = −ln(1−x) increases strictly for x < 1 and vanishes at zero.
Differentiating the power series gives Liₛ′(x) = Liₛ₋₁(x)/x, with
derivative one at zero. The derivative identity extends along the real
axis below the cut by analytic continuation. Inductively, every previous
order has the sign of x away from zero. The derivative is positive and
the function increases strictly. For s ≥ 2 the series converges at
one, giving continuity there by domination by the summable 1/kˢ.
Use floor at the lower argument and ceiling at the upper one.

Keep original interval endpoints and singleton balls unchanged.
For a nontrivial ball compare against one exactly and project endpoints
outward at p + 16 digits. A lower endpoint rounded down is below −1
precisely when the original endpoint was, and an upper endpoint
rounded up exceeds one precisely when the original did. A discarded
upper end can overflow above the cut. Only valid points need scalar
evaluation.

For the order-one logarithm, if the projected distance from one would
retain fewer than eight guard digits, repeat the projection from the
original components with double the precision, up to 8,192 digits.
If only rounding introduces the pole at the cap, return
`RealError::Unresolved`. For higher orders one itself gives a valid
upper argument even when rounding introduces it.

## Work and evidence

Use 1 to 128 output digits. Unsupported order, precision or lower
argument and refused scalar rounding give `RealError::Limit`. Other
arithmetic failures propagate. The [scalar kernel](../math/polylog.md)
encloses the series with geometric or alternating bounds, Euler's
transform, directed logarithms and duplication. It uses up to 320
working digits. Certification can fail at a rounding boundary.

The [tests](../../crates/numkit/tests/real/polylog.rs) reuse [Arb references](../../crates/numkit/tests/polylog.txt)
for 29 signed arguments, including the finite endpoint at one. They
also check mixed measurements, distances of 10⁻⁵⁰⁰⁰ from the pole,
projection exhaustion, directed underflow and overflow of a discarded
upper endpoint. Run from the repository root with
`cargo test --locked --features real,solve --test real polylog::`.
