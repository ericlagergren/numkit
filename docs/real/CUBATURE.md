# Validated integration over finite boxes

[`cubature::integrate`](../../crates/numkit/src/real/cubature.rs) encloses an integral over the
product of N finite decimal intervals. Supply the initial and final
coordinate arrays, precision p, an absolute width target, a panel
budget and a function that bounds the integrand on each closed box.

The callback must enclose **every value of the same integrable function**
on the supplied box, including its boundary. Point samples alone cannot
establish this. Use outward interval arithmetic and account for all
approximation error. The callback receives a fresh p-digit context at
each call and must report its own failures.

## Enclosure and orientation

For each axis place the smaller endpoint first. If any two corresponding
endpoints agree, the integral is exactly zero and there are no calls.
Negate the final interval if an odd number of axes were reversed.

For a box B with side lengths hᵢ and callback bounds [a,b], positivity
of the integral gives

    a V ≤ ∫_B f ≤ b V,   V = ∏ hᵢ.

Compute **both** lower and upper bounds on each length and on V. For
instance, if a > 0, multiplying a by an upward-rounded volume could
exclude the true integral. Multiply the full volume interval and range
interval. These operations use p + 16 digits and round outward.

When bisecting, intersect each new range with its parent's retained
range. Two boxes touching on a face, edge or corner share at least one
point of the same function. Their ranges must overlap. Disjoint ranges
give `RealError::Domain`. These consistency checks cannot detect every
incorrect callback.

The boxes in a complete partition have pairwise disjoint interiors and
cover the domain. Their shared boundaries have measure zero. The sum
of their integral intervals therefore encloses the full integral.
Recompute this sum with guard digits, round outward to p digits and
intersect with the previous answer. Every successful refinement thus
retains or tightens the previous bounds. Disjoint answers signal an
inconsistent enclosure.

## Adaptive subdivision

Choose the splittable panel with the largest upward-rounded width of
its integral interval. Prefer the earlier panel on a tie, with the lower
child first. Within a panel choose the axis with the fewest previous
splits on its branch among those with a strict interior midpoint at p
digits. Ties favor the lower axis index. Split at the represented
midpoint. The children need not have equal lengths.

This rule balances cuts without assuming comparable physical units.
It can spend evaluations on coordinates where the function barely
changes. Broad or uninformative bounds can prevent improvement and
high dimensions can require many panels. If a panel already has a
singleton integral in the internal calculation, further splitting it
cannot improve that estimate.

The [tests](../../crates/numkit/tests/real/cubature.rs) integrate x + y over [0,2] × [0,1].
The exact answer is 3. The retained intervals at successive panel
counts illustrate the full-width stopping criterion.

| Panels | Calls | Bounds | Width |
| ---: | ---: | --- | ---: |
| 1 | 1 | [0, 6] | 6 |
| 2 | 3 | [1, 5] | 4 |
| 3 | 5 | [1.25, 4.75] | 3.5 |
| 4 | 7 | [1.5, 4.5] | 3 |

## Stops and limits

Compare the upward-rounded **full width of the returned bounds** at
p digits against the nonnegative target. `Stop::Target` confirms this
test. `Stop::Budget` means the permitted panel count was reached.
`Stop::Stalled` means all panels are exact internally or lack a strict
interior midpoint on every axis. Rounding the final endpoints alone
can prevent meeting the target. Every stop preserves an enclosure.
Callback or arithmetic errors abort the computation.

Choose a positive dimension N up to `cubature::MAX_DIMENSION` and a
positive panel budget b such that 2b − 1 callback evaluations fit in `usize`. Use a positive p with
room for 16 guard digits in `Context::MAX_PRECISION`. Each external
argument or callback endpoint can use that full context limit for
its coefficient. A nondegenerate run ending at m panels uses 2m − 1
callbacks, O(m N) interval storage and O(m² N) operations including
adjacency checks and repeated complete sums. Intermediate products
or widths can overflow even if the final integral is representable.

## Signed midpoint refinement

[`integrate_midpoint`](../../crates/numkit/src/real/cubature/curvature.rs) uses the same panel
budget and orientation as `integrate`. Supply one joint callback for a
twice continuously differentiable function. Its inputs are the full
panel B, a smaller box C containing B's exact geometric center and a
fresh p-digit context. Return three kinds of outward enclosures.

* `range` bounds all function values on B.
* `center` bounds all function values on C.
* `second[i]` bounds the pure second partial derivative in coordinate i
  on **all of B**, including the boundary.

Compute C with guard digits, halving before adding and intersecting each
result with its original axis. The exact center need not have a short
decimal representation. The rounded point used by the subdivision
policy alone may miss it.

### Why the correction encloses the mean

Consider a single coordinate with midpoint c and side length h, holding
the others fixed. If the second derivative lies in D on that interval,
Taylor's theorem bounds the difference from the tangent at c by
(x − c)² D / 2. The linear term has zero average. Since the average
of (x − c)² is h²/12, the coordinate average lies in

    f(c) + (h² / 24) D.

Replace one coordinate average at a time by evaluation at the
corresponding midpoint. In each difference the other coordinates are
either fixed at their midpoints or averaged over their intervals.
These operations preserve the same signed derivative bounds. Adding
the differences by telescoping gives the panel mean enclosure

    center + Σᵢ (hᵢ² / 24) second[i].

Mixed derivatives are unnecessary. For example, the product of eight
coordinates is affine along each individual axis. Every correction
vanishes and a single joint callback can establish its exact integral.

Intersect the resulting mean with the whole-panel range, then multiply
by the volume. Only the pointwise function and derivative bounds have
to agree at common faces and with their parent panel. The corrected
means of adjacent panels can be disjoint. In the
[tests](../../crates/numkit/tests/real/cubature_midpoint.rs), x⁴ on [0,2] gives a parent mean
in [1,9]. After splitting at 1, the two mean bounds are [1/16,9/16]
and [89/16,113/16]. The first excludes even the parent mean interval.
Their combined integral interval [45/8,61/8] contains 32/5.

The same hard limits and callback count apply. The additional data
cost O(N) intervals per panel. Derivative intervals that include both
large positive and large negative values may give little improvement.
Providing rigorous bounds on C and on the second partials is the
caller's responsibility.
