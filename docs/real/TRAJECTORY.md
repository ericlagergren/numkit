# Enclose a constant affine differential equation

[`trajectory::enclose_affine`](../../crates/numkit/src/real/trajectory.rs) takes A, b, x, elapsed
time T, a Taylor degree m and a decimal output precision p. The result
encloses every coordinate of y(t) satisfying

    y′(t) = A y(t) + b,   y(0) = x,   t ∈ T.

Each entry of A, b and x can range independently over a closed finite
interval. Each realization of A and b stays fixed along its trajectory.
For time-dependent or state-dependent coefficients these bounds do
not apply.

| T | States covered |
| --- | --- |
| [2, 2] | The endpoint at elapsed time 2 |
| [0, 2] | The entire forward path through time 2 |
| [−2, 0] | The entire backward path through time −2 |
| [−1, 2] | Both directions, including the initial state |

For example, position and velocity under unit acceleration from rest
have A = [[0, 1], [0, 0]], b = [0, 1], x = [0, 0]. At degree two on
[−1, 2] the result is [0, 2] for position and [−1, 2] for velocity.
The omitted terms vanish identically. See the
[runnable example](../../crates/numkit/src/real/trajectory.rs).

## Scaled Taylor bound

Let d = max |t| over T. For d = 0 return x rounded outward. Otherwise
set u = t/d, S = d A. Then |u| ≤ 1 and the coefficients of the
solution of dy/du = S y + d b satisfy

    v₀ = x
    v₁ = S x + d b
    vⱼ₊₁ = S vⱼ / (j + 1),   j ≥ 1.

Scaling the matrix first permits small elapsed times with very large
entries, or conversely. The algorithm accumulates each included
uʲ vⱼ using outward-rounded intervals. Even powers use repeated products
of the interval square of u, which has lower bound zero when T crosses
zero. This retains nonnegativity across a change of direction.

For each possible constant matrix use the infinity norm. Bound ‖S‖∞ by
the maximum over rows of the **sum** of the largest absolute endpoint
of each entry. This gives a common upper bound M for all realizations.
Starting at j = m + 1, every subsequent coefficient satisfies

    ‖vⱼ₊₁‖∞ ≤ M ‖vⱼ‖∞ / (j + 1) ≤ q ‖vⱼ‖∞,
    q ≥ M / (m + 2).

Take the upper bound R from the largest absolute endpoint of the
computed interval vector vₘ₊₁. If R = 0 the recurrence is exactly zero
thereafter and `ratio` is absent. Otherwise require q < 1. Because
|u| ≤ 1, every coordinate of the omitted tail has absolute value at
most R / (1 − q) by the geometric series. The row sums and q round
upward, the denominator rounds downward and must remain strictly
positive, and the final radius rounds upward.

`Report::state` includes this radius on both sides. `Report::remainder`
only bounds truncation. The state widths also include input uncertainty,
arithmetic rounding and loss of correlation as the same intervals appear
in several products. `Report::ratio` retains the working precision of
p + 16 significant digits. State endpoints and the reported radius
round outward to p digits.

## Costs, limits and checks

The limits are 1–8 coordinates, degree 0–512, precision 1–512 and up
to 4,096 digits per input coefficient. Work is O((m+1) N²) interval
operations with O(N²) storage for dimension N. Invalid limits or a
ratio bound reaching one give `RealError::Limit`. A higher order or a
shorter interval can restore the geometric bound. Intermediate overflow
and other arithmetic errors propagate. Directed underflow may widen
the result near zero.

The [tests](../../crates/numkit/tests/real/trajectory.rs) cover exact nilpotent systems through
dimension eight, uncertain triangular systems, signed rotations, damped
forcing, extreme time scales and the strict ratio threshold. Independent
Arb intervals for sin, cos and exp at ±1/2 and ±1 use adjacent decimal
endpoints 10⁻⁶⁰ apart. The fixture comments specify the precision and
integer extraction used to reproduce them.
