# A verified nonlinear ODE step

[`picard::enclose_step`](../../crates/numkit/src/real/picard.rs) encloses y′ = f(t,y) for every
starting state in a closed box X. Supply exact decimal times a and b,
a candidate closed state box B containing X, and a callback that bounds

* f(t,y),
* its explicit time derivative at fixed state,
* its state Jacobian J with entries Jᵢⱼ = ∂fᵢ/∂yⱼ.

The field must be continuously differentiable on a neighborhood of
T × B, where T is the closed interval joining a and b. The bounds
must account for rounding on **all** input pairs in each time and
state box. They may also cover a family of fields, for example with
uncertain parameters. In that case each parameter realization must
remain fixed for the step. Detected contradictions give an error,
but these checks cannot verify the callback's mathematical assumptions.

A successful return certifies a unique solution for each initial
condition and fixed field. The returned `path` covers all states
on T and `endpoint` covers every final state at b. Interval dependency
can overestimate both sets. Neither box asserts that each enclosed
state is reachable. See the [tests](../../crates/numkit/tests/real/picard.rs) for examples.

For a proposed trajectory, [validate a polynomial](PICARD-POLYNOMIAL.md)
by bounding its differential equation residual. This also applies when
the scaled Lipschitz bound reaches or exceeds one.

## Existence and uniqueness

Let h = b − a and H be the interval joining 0 and h. Compute an
outward enclosure of the difference of the original times. Even
a small difference at a large time must be retained. For a nonzero
step evaluate F = f(T,B) and the derivative bounds on T × B.
Require both

    X + H F ⊆ B
    q = |h| maxᵢ Σⱼ sup |Jᵢⱼ(T,B)| < 1.

The inclusion uses a fused interval product and sum. For q, multiply
each magnitude by the step bound before accumulating the row upwards.
The proof uses this initial bound even when later Jacobian estimates
are narrower. Touching the boundary of B is permitted. A q reaching
one, including by outward rounding, fails the strict test.

For any starting state x in X consider the operator on continuous
paths taking values in B,

    (P y)(t) = x + ∫ₐᵗ f(s,y(s)) ds.

These paths form a complete space under the supremum of the vector
infinity norm. An average of field values remains in F, so the first
test maps this space into itself for either orientation. The state box
is convex. The mean value bound from the Jacobian therefore gives
‖P y − P z‖ ≤ q ‖y − z‖. The contraction theorem supplies the unique
solution. Failure of either test gives `RealError::Unresolved`. It
may help to change the tube or shorten the step.

## Tightening both enclosures

Evaluate the field separately on {a} × X. For the current full-time
tube Y let F enclose f(T,Y) and let V enclose f(a,X). Along any
solution,

    y″ = ∂f/∂t + J f ∈ A.

Use the derivative and field bounds on T × Y to compute A. For D = H
to enclose the path or D = {h} to enclose the endpoint, intersect

    X + D F
    X + D V + D² A / 2.

The first inclusion again follows from the integral. The second
follows by Taylor's theorem componentwise, with the intermediate
time in T even when b < a. Compute the last product as D times
((D times A) / 2) so the square of a very long step need not fit.
Repeated factors can widen the interval. Keep intersections with
all earlier bounds and clip the endpoint to the current path.

The first pass uses Y = B. Each refinement re-evaluates on the
previous path enclosure, intersects all field and derivative bounds
with their predecessors and tightens the start values by the same
full-time bounds. These restrictions remain valid by induction since
the true paths stay in every Y and X remains included. The initial
existence proof continues to apply. The narrowed tube need not pass
a new self-map check.

## Work, rounding and stops

Use a positive number of coordinates up to `picard::MAX_DIMENSION`, a
positive p with room for 16 guard digits in `Context::MAX_PRECISION` and
a refinement budget r such that 2 + r field evaluations fit in `usize`. External endpoints,
including callback results, may use the full context limit for their
coefficients. The callback receives
a fresh decimal context with p + 16 digits. The contraction bound
retains its working precision to preserve the strict inequality.
Round states outward to p digits, clip the path to B and clip the
endpoint to the path. A clipped endpoint may retain more than p digits.

* `ZeroStep` validates the inputs and returns the rounded starting box
  clipped to B. Equal times need no field evaluations.
* `Stable` means a refinement changed neither working state enclosure.
  The actual solution may have considerably narrower bounds.
* `Budget` means all permitted refinements were used. Even with zero
  refinements a nonzero step must pass both proof checks.

A successful nonzero step with r refinements uses 2 + r field calls.
The interval work outside the callback is O((r+1) N²) for dimension
N, with O(N²) working storage. Callback and arithmetic errors propagate.

For example, with y′ = y², y(0) = 1, h = 0.2 and B = [1,1.5],
the Picard image is [1,1.45] and q = 0.6. The first Taylor bound
encloses y(0.2) in [1.24,1.335]. The exact endpoint is 1.25.
Subsequent passes narrow the overestimate.

```sh
cargo test --locked --features real,solve --test real picard::
```

## Cover a longer interval

Use [`picard::integrate`](../../crates/numkit/src/real/picard/adaptive.rs) to bisect rejected time
intervals in either direction. Supply the same field contract as above
and a callback that proposes a tube for each trial. The tube callback
receives the exact start and end times in integration order, the current
endpoint box, and a fresh decimal context with 16 guard digits. Its
result must contain the starting box. A callback may decline a trial
by returning `RealError::Unresolved`.

Every accepted step passes both Picard checks. It contributes its
entire path to the coordinate hull and its rounded endpoint box
becomes the next starting box. Every possible trajectory reaches a
point in that box, so induction covers the whole certified prefix.
Reusing the full box for each member of a fixed parameter family can
lose correlations across steps. For example, y′ = c t with c in [1,2]
and y(−1) = 0 always gives y(1) = 0. At t = 0 the intermediate state
−c/2 belongs to [−1,−1/2]. Advancing each such state with every c
can give a wider final enclosure. The proof adapts to failures of
certification and does not target a particular accuracy.

A rejection from either callback or a failed proof discards the whole
trial. Try the first half next and save the other half on a stack.
Use a fused half-sum at p + 16 digits to choose a cut strictly between
the two represented times. The two substeps share that exact time,
even if the rounded midpoint means their durations differ. Only
`RealError::Unresolved` triggers this retry. All other errors,
including an invalid proposed tube, propagate immediately.

* `AdaptiveStop::Reached` covers the entire requested interval. Equal
  times need no trial, even with a zero budget.
* `AdaptiveStop::Budget` reports the prefix completed before the trial
  limit. Reaching the end on the last trial still gives `Reached`.
  A rejected final trial gives `Budget` without trying to bisect again.
* `AdaptiveStop::Stalled` reports the same kind of prefix when no
  strictly interior midpoint could be formed for a retry.

Inspect `time` before using the result. If no trial succeeded, the
endpoint and path are the exact original initial box. A successful
call uses exactly `accepted + rejected` tube calls, at most `max_trials`.
`evaluations` counts every field call including those made in rejected
trials. With r refinements allowed per trial, each trial uses up to
2 + r field calls. The solver checks for overflow of the actual
evaluation count across trials. The pending stack grows by at most one time per
rejection.

The [adaptive tests](../../crates/numkit/tests/real/adaptive_picard.rs) exercise both orientations,
time coverage under every prefix budget of a four-step trajectory, a
rejection during refinement, parameter dependence, a singular horizon
and a stall following an accepted step.

```sh
cargo test --locked --features real,solve --test real -- adaptive_picard:: picard::
```

## Control the local remainder and evaluate the trajectory

[`integrate_controlled`](../../crates/numkit/src/real/picard/adaptive/control.rs) takes the same
inputs as `integrate`, plus one nonnegative absolute goal per coordinate.
It returns the certified prefix in `progress` and one quadratic segment
for each accepted step. Each segment covers its closed time interval.
Use `segment.enclose(&time_box, precision)` for a point or interval inside
it. Both segments cover a shared endpoint. Zero accepted steps give an
empty list, with the exact initial box in `progress`.

Consider one coordinate on the step from a to b. Let h = b − a and
τ = t − a, with either sign of h. Use the final proof's enclosures V
of the starting velocity and A of y″ throughout the step. Choose decimal
midpoints v and c respectively, preserving singleton values. Use the
actual rounded choices when bounding

    u = sup |V − v|,    w = sup |A − c|,    d = |h|² w / 2.

Taylor's integral formula gives

    y(a+τ) = y(a) + τ y′(a) + τ² c/2
             + τ² ∫₀¹ (1−s) [y″(a+τ s) − c] ds.

Thus d bounds the local remainder throughout the step for the exact
starting state and velocity. This is `local_error`. Accept only if every
component meets its goal. Otherwise discard the entire trial and follow
the same bisection, budget and precision rules as for a failed proof.
`accuracy_rejections` counts this subset of `progress.rejected`. No
additional field calls are needed. For example, for y′ = 3t² the
acceleration range 6t gives d = 3 |h|³ / 2 when the centers and ranges
are exact. A goal of 3/128 accepts quarter steps.

### Accumulated error and endpoint rounding

The nominal trajectory starts at the rounded midpoint of the initial
box. Each piece is P(τ) = C + τ v + τ² c/2 with C equal to the previous
piece's exact nominal endpoint. This defines a continuous piecewise
quadratic independent of any subsequent rounding. Start E at an upper
bound on the distance from each initial value to its chosen midpoint.
For each accepted step, update the bound coordinate by coordinate,

    E ← E + |h| u + d.

Indeed the starting discrepancy is at most the previous E. The linear
term contributes at most |h| u and Taylor's integral contributes at
most d. This proves that the updated `error` covers every point of the
new segment, including its endpoint. V encloses derivatives evaluated
on the actual starting state box. The nominal trajectory need never be
used as an input to the field.

Two distinct enclosures propagate. The Picard step takes the previous
outward-rounded solution box, so rounding and lost parameter correlations
can widen V and A. Separately, `constant` encloses the exact C by
evaluating the previous nominal polynomial with outward operations at
p + 16 digits. Its width captures rounding in this evaluation. To
evaluate any segment independently, use this interval as the constant,
the stored `velocity` and `acceleration` as v and c, then add [−E,E]
and round outward. The accumulated E and the widths of these enclosures
can all exceed the local goal. For instance a family of constant but
uncertain velocities has d = 0 while the trajectories diverge.

All bounds use outward arithmetic. Scale by h twice in succession to
avoid forming a possibly unrepresentable h² on a long step. Limits
match the adaptive solver, with up to `Context::MAX_PRECISION` digits per goal.
The extra work and storage for retained coefficients are linear in the
number of coordinates per accepted step. Any arithmetic failure
propagates.

Run the [controlled integration tests](../../crates/numkit/tests/real/controlled_picard.rs) with
`cargo test --locked -p numkit --features real,solve --test real -- controlled_picard::`.
