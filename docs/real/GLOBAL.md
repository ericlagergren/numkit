# Global minimization with interval bounds

[`global::minimize`](../../crates/numkit/src/real/global.rs) bounds the infimum of a real
function on a nonempty finite Cartesian box. Each coordinate is a
`Bounds`. A singleton fixes that coordinate. The function need not be
continuous or differentiable, and the infimum need not be attained.

## Two callback contracts

* `range(X, cx)` must enclose every value of f on the whole **closed**
  sub-box X, including the boundary.
* `evaluate(x, cx)` must enclose f(x) at the supplied feasible point x.

Both callbacks must refer to the same function and account for rounding.
Each receives a fresh decimal context at p significant digits. A common
choice is to use interval arithmetic in both, replacing each point
coordinate with its singleton interval in the second callback. See the
[runnable constrained minimum example](../../crates/numkit/src/real/global.rs) for x² on [1,3].
Its unconstrained stationary point is outside the box. The probe at
the lower endpoint proves the global minimum is 1.

## Why the gap is valid

The leaves form a closed cover of the original domain. Let L be the
least lower endpoint of any leaf's function range. For each probed
point, intersect its value with the range of every containing box.
Let x be the point whose resulting upper bound U is least. Then

    L ≤ inf f ≤ f(x) ≤ U.

`Report::point` is x and `value` is its enclosure. `minimum` is [L,U]
and `gap` rounds U − L upward to p significant digits. The two
intervals retain the supplied bounds and their intersections, which
can have more digits than p. A small gap bounds objective suboptimality.
It gives no guarantee about distance to a minimizer.

If a leaf lower bound exceeds U, the leaf is strictly worse than an
evaluated point. Such leaves are counted in `pruned`. Equality can
still contain a minimizer. In either case no further subdivision there
can improve U while the current lower bound holds. Keep every leaf
in the lower-bound scan, including pruned leaves and those with no
representable interior split.

## Search order

1. Probe the rounded midpoint, clipped coordinatewise to the domain,
   then the all-lower and all-upper corners. Skip duplicate points.
2. Among splittable leaves that could improve U, prefer the smallest
   lower bound, then the fewest previous splits on that branch, then
   the earlier leaf. A lower child precedes its upper sibling.
3. Split the axis with the fewest previous cuts and a strictly interior
   midpoint at p digits. Break ties by coordinate order. The two children
   cover the entire parent even when rounding makes their sizes unequal.
4. Intersect child ranges with their parent's retained range and check
   overlap with all touching leaves, including contacts at a corner.
   Update existing samples in the child, then probe its clipped center
   if new. A domain consisting of one point can use both callbacks to
   tighten its lower bound.
5. Recompute L and select U with its matching point and value. The
   earliest sampled point wins equal upper bounds. L can only increase
   and U can only decrease or remain unchanged.

This rule can spend many splits on uninformative boxes. Uncertainty in
the point or range callbacks can limit progress even when the boxes are
small. Detected contradictions return `RealError::Domain`. Passing the
consistency checks does not prove the callback contract.

## Stops, work and tests

`Stop::Target` means the upward absolute gap is at most the requested
nonnegative target. `Stop::Budget` means all permitted splits have been
used. `Stop::Stalled` means no leaf that could improve the upper bound
can split further at this precision. All three outcomes preserve the
global bound and feasible point.

Use at least one axis, up to `global::MAX_DIMENSION`, a positive precision p
and a split budget s such that 3 + 2s potential point probes fit in `usize`.
The limit for p and each external coefficient is `Context::MAX_PRECISION`,
which leaves room for exponent arithmetic and internal offsets on this platform.
For s completed splits the search uses
1 + 2s box calls, at most 3 + 2s distinct point calls, O((s+1)N)
stored intervals and O((s+1)² N) comparisons. Callback and arithmetic
errors propagate, including overflow while bounding the gap.

The [tests](../../crates/numkit/tests/real/global.rs) include a two-well polynomial, a constrained
mixed-corner minimum, a quadratic on a box crossing zero, equal upper
bounds with different point values, an unattained infimum, stalled
leaves, contradictory callbacks and a 257-split budget.

## Simultaneous inequalities

[`global::minimize_constrained`](../../crates/numkit/src/real/global/constraints.rs) minimizes f
on the portion of a closed box where every gᵢ ≤ 0. Use at least one
inequality, up to `global::MAX_CONSTRAINTS`.
Both callbacks return `Values` for f and all gᵢ in a fixed order. Enclose
these functions on the **entire** input box, including infeasible points.
The algorithm probes even excluded boxes and checks for contradictions
across their boundaries. It cannot handle an objective that is undefined
on part of a supplied box.

Intersect the ranges of every function with the corresponding parent
range. If a constraint's lower endpoint is **strictly positive**, no
point of that leaf is feasible. Count the leaf in `infeasible_boxes`
and omit it from the lower-bound scan. This is separate from `pruned`,
which counts remaining leaves strictly worse than a feasible point. A
zero lower endpoint can be an equality contact. All nonexcluded leaves
still cover the feasible set, even when different inequalities eliminate
different leaves.

A point may supply U only if **every** constraint upper endpoint there
is nonpositive. As new boxes tighten the bounds at existing probes,
the search rechecks their feasibility. At a singleton domain both
callbacks contribute to the proof. A positive lower bound at the sole
point can therefore exclude the whole domain.

* `Infeasible` requires exclusion of every leaf. The search stops
  immediately on proving this, even at the split limit.
* `Unresolved` means some leaves remain but no point is certified.
  Their least objective lower bound L satisfies L ≤ inf f **if there
  is a feasible point**. No upper bound or objective gap is claimed.
* `Feasible` carries a certified point x with the same guarantee
  L ≤ inf f ≤ f(x) ≤ U as above, now on the constrained domain.

Before a point is certified, select the shallowest splittable nonexcluded
leaf, breaking ties first by the least objective lower bound and then
by leaf order. This keeps a loose but promising objective bound from
monopolizing the search for a witness. After certification, use the
objective-first order above. Budget exhaustion or a precision stall
can leave either a feasible or an unresolved result. For M constraints,
storage and comparison costs scale with N + M in place of N.

See the [example](../../crates/numkit/src/real/global/constraints.rs) minimizing x subject to x ≥ 1
and [tests](../../crates/numkit/tests/real/global_constraints.rs) on a curved feasible region,
exclusion by different constraints, and equalities imposed by pairs
of inequalities. For example, the set 3x = 1 is nonempty but contains
no finite decimal probe. The search can bound x from below and still
leave feasibility undecided.
