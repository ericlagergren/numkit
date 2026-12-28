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

Choose N in 1–8, p in 1–512 and a budget of 1–256 panels. External
arguments and callback endpoints may have up to 4,096 digits per
coefficient. A nondegenerate run ending at m panels uses 2m − 1
callbacks, O(m N) interval storage and O(m² N) operations including
adjacency checks and repeated complete sums. Intermediate products
or widths can overflow even if the final integral is representable.
