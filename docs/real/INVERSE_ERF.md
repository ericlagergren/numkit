# Measured inverse error functions

[`RealSet::erf_inv_at(p)` and `RealSet::erfc_inv_at(p)`](../../crates/numkit/src/real/erf/inverse.rs)
enclose the inverse error functions on the valid part of a closed
decimal interval or ball. Request positive precision p. Noncentral
finite endpoints and projections of balls with positive radius require
room for 2p + 24 digits within `Context::MAX_PRECISION`.

| Method | Open domain | Order | Value at the center |
| --- | --- | --- | --- |
| `erf_inv_at` | (−1, 1) | increasing | preserves signed zero |
| `erfc_inv_at` | (0, 2) | decreasing | zero at one |

An empty input gives `Empty`. A nonempty input disjoint from the open
domain gives `Undefined`, including a singleton at a domain edge.
An interior measurement gives `Defined`. When the measurement also
contains an excluded edge, `Partial` encloses the image of the valid
part as a ray or the entire line. For example, the inverse of erfc
on [0, 1] gives a lower bound of zero and no finite upper bound.

## Endpoint selection

Use the original endpoints for intervals and singleton balls. For a
ball with positive radius, test membership of both domain edges in
the original ball. Project the two endpoints outward at 2p + 24
digits. Each domain edge is exactly representable, so a projection
lying wholly outside the open domain proves disjointness.

If the projection reaches an edge absent from the original ball, retry
from that ball with twice the precision, up to `Context::MAX_PRECISION`.
Also retry when an inexact projection close to the center or an edge
may have lost displacement digits. At the cap, spurious edge contact gives
`RealError::Unresolved`. Uncertainty about the center can widen the
enclosure safely. The sign is applied before final directed rounding.

## Inverting the smaller tail

Let d be the distance of a finite endpoint from the center and y the
absolute value of its inverse. In both cases erf(y) = d. Except near
the center, compute q = (1 − d)/2 directly from the distance to the
nearest domain edge. For example, a tiny positive erfc argument x
gives q = x/2. Then y = Q⁻¹(q)/√2 using the
[standard normal inverse survival function](../../crates/numkit/src/real/erf/normal/inverse.rs)
at p + 16 digits. The [initial bracket](EVIDENCE.md#standard-normal-quantiles)
grows with the tail probability's exponent. A nonpositive lower bound
for q gives `RealError::Limit`. Inconclusive comparisons can give
`RealError::Unresolved`. Arithmetic errors propagate.

For d < 10^(−⌊p/2⌋−5), as checked on the upper bound for d, this
normal probability could round to 1/2. Instead, put z = d√π/2, so

```text
z = ∫₀ʸ exp(−t²) dt.
```

Here 0 ≤ z ≤ d ≤ 1/4. Using exp(−t²) ≥ 1 − t², the integral to 2z
is at least 2z − (2z)³/3 ≥ z. Strict monotonicity implies y ≤ 2z.
Integrating 0 ≤ 1 − exp(−t²) ≤ t² now gives

```text
0 ≤ y − z ≤ y³/3 ≤ 8z³/3.
```

Evaluate these bounds at w = 2p + 24 working digits with the
directed π series budgeted at 8w + 18 terms. The bounds need not be
adjacent on the output grid.

## Evidence

The [tests](../../crates/numkit/tests/real/inverse_erf.rs) include exact edge contacts,
order reversal, forward round trips, tiny offsets from one and
subnormal output. The paired [Arb generator](../../tools/inverse_erf_ranges.py)
evaluates both inverses independently at corresponding arguments,
checks overlap and stores outward bounds on the union. The smallest
positive erfc argument in the corpus is 10⁻⁸⁹⁰.

From the repository root with python-flint 0.9 installed, run

```sh
python3 tools/inverse_erf_ranges.py | diff -u crates/numkit/tests/real/inverse_erf_ranges.txt -
cargo test --features real,solve --test real -- inverse_erf:: normal_inverse:: normal::
```
