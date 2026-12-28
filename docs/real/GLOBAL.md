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

Use 1–8 axes, p from 1 through 512, 0–256 splits and at most 4,096
digits per external coefficient. For s completed splits the search uses
1 + 2s box calls, at most 3 + 2s distinct point calls, O((s+1)N)
stored intervals and O((s+1)² N) comparisons. Callback and arithmetic
errors propagate, including overflow while bounding the gap.

The [tests](../../crates/numkit/tests/real/global.rs) include a two-well polynomial, a constrained
mixed-corner minimum, a quadratic on a box crossing zero, equal upper
bounds with different point values, an unattained infimum, stalled
leaves, contradictory callbacks and the full 256-split budget.
