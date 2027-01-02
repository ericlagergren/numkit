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

Use a positive number of coordinates up to `trajectory::MAX_DIMENSION` and a
degree m such that the tail divisor m + 2 fits in `usize`. Choose a positive precision p with room
for 16 guard digits in `Context::MAX_PRECISION`. Each input coefficient
may use the full context limit. Work is O((m+1) N²) interval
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

## Subdivide a longer time interval

[`enclose_subdivided`](../../crates/numkit/src/real/trajectory/subdivision.rs) accepts a
`Subdivision` with `steps`, `order`, `precision` and `include_path`.
For s steps it divides both endpoints of T outward by s to obtain
Δ. The initial box of each step is the preceding endpoint box with
all its uncertainty and Taylor padding.

* `endpoint.state` encloses y(t) for every t in T. Each trajectory
  with time t uses s increments of t/s, each of which lies in Δ.
* If requested, `path.state` encloses y on the entire interval joining
  zero to T. Each segment starts at its own preceding endpoint box.
  Its elapsed subinterval joins zero to Δ, so it covers all fractions
  of the step. The returned box is the coordinatewise hull over those
  segments and the initial state.

For example, a single Taylor step for y′ = y, y(0) = 1 at t = 12
and degree 8 gives q = 12/10. Twelve equal steps reduce q to 1/10
on every step. Increasing the step count can make the bounds *wider*
on some problems. Interval operations lose the dependence between
successive uses of the same elapsed time, matrix and forcing. Even
constant velocity can give a nonsingleton result if t/s requires
outward rounding.

### Accumulated truncation

For a fixed realization and elapsed increment h, let Fₕ denote the
exact flow and Pₕ its exact Taylor polynomial through degree m. The
linear part of Pₕ as a function of the starting state is

    I + hA + (hA)²/2! + … + (hA)ᵐ/m!.

For every segment time, |h| ≤ d = max |Δ|. With M bounding ‖d A‖∞,
the operator norm of the polynomial's linear part is at most

    G = 1 + M + M²/2! + … + Mᵐ/m!.

The code bounds G by outward evaluation in nested form. It skips
this calculation while the inherited truncation is zero.

Write z for the true initial state of a segment, w for the result of
composing the preceding **exact polynomials** and E for a bound on
‖z − w‖∞. The step's input box includes z. Its local tail R therefore
bounds ‖Fₕ(z) − Pₕ(z)‖∞. The triangle inequality gives

    ‖Fₕ(z) − Pₕ(w)‖∞ ≤ R + G E.

Begin with E = 0 and carry this upper bound forward. When requesting
the path, also apply it with the local tail on the whole segment,
using the **incoming** endpoint value of E. Take the maximum over
all segments. The endpoint and path reports each have their own
`accumulated_remainder`.

This diagnostic describes truncation alone. It is independent of any
claim about the width of the final interval, which also accounts for
uncertainty and rounding. The state box already includes the effects
of previous truncation. Adding G E to the state box again would count
that contribution twice.

The same degree and input limits apply as for one step. Allow room
for 32 guard digits in `Context::MAX_PRECISION`.
Choose a positive step count s. The product s(m + 1), doubled when
requesting the path, must fit in `usize`. This product is checked before
reserving the step workspaces. Inter-step enclosures use p + 16 digits
and each local series uses another 16 guard digits. The solver stores
only the current endpoint and path hull. A failure in a later segment
or in bounding the propagated tail returns an error for the whole call.

The [subdivision tests](../../crates/numkit/tests/real/trajectory_subdivision.rs) check the error
recurrence directly. At t = 2 with two degree-one steps for y′ = y,
y(0) = 1, the first remainder bound is 3/4. The next local bound is
33/16 and G = 2. Their combination gives 57/16 before outward rounding.
Other tests cover rotations in both directions, exact nilpotent flows,
uncertain data, the step budget and a nonterminating time increment.
