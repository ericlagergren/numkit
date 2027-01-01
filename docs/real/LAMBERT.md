# Real Lambert W branches on measurements

Both branches invert f(w) = w exp(w). The sign of
f′(w) = (w+1) exp(w) changes at −1, where f(−1) = −1/e.

| Method | Real domain | Values | Direction |
| --- | --- | --- | --- |
| `x.lambert_w0_at(p)` | [−1/e, +∞) | [−1, +∞) | Increasing |
| `x.lambert_wm1_at(p)` | [−1/e, 0) | (−∞, −1] | Decreasing |

On the measurement [−1, 0], the principal branch gives a bounded
partial image [−1, 0]. The lower branch gives the partial ray
(−∞, −1]. An input containing only zero has no lower branch value.
Empty measurements remain empty.

## Resolving the branch point

Use a strict bracket l < −1/e < h. Start with l = −1/2 and h = −1/4.
When needed, compute directed bounds on exp(−1), then negate them and
reverse their order. The decimal bounds are strict because e is
irrational.

* An outward upper endpoint ≤ l proves that the entire measurement
  misses both domains.
* An outward lower endpoint ≥ h proves that the entire measurement
  is to the right of the branch point.
* Exact membership of both l and h in the original interval or ball
  proves a crossing. Use −1 as the exact value at the clipped end.

Otherwise refine the threshold and project the original ball again.
Interval endpoints and singleton balls keep their exact values. For
the lower branch, a nonnegative measurement is undefined. If the
measurement has negative values and contains zero, the lower branch
extends to −∞. An upper endpoint projecting to zero while the original
measurement excludes zero requires refinement. This distinction keeps
a finite but very negative value separate from an unbounded ray.

Evaluate the required endpoints with the [directed scalar kernels](../math/lambert-w.md).
On the decreasing branch use the left argument for the upper value
and the right argument for the lower value. The scalar solver checks
its Newton proposal by separately bounding w exp(w) on the chosen
branch and testing the two rounding decisions. Tiny arguments on the
principal branch use the bound 0 < x − W₀(x) < 2x².

## Limits and checks

Use positive precision within the decimal context's range. Comparisons
start at p + 24 digits, doubling up to `Context::MAX_PRECISION`. If the
domain comparison remains open at that precision, the result is
`RealError::Unresolved`. The scalar solver can refuse a rounding
decision even after the branch is known, especially near −1/e.
Unsupported work and scalar failures give `RealError::Limit`.
Arithmetic errors propagate. The binary adapter still uses a 512-digit
decimal budget.

The [tests](../../crates/numkit/tests/real/lambert.rs) use [Arb intervals](../../crates/numkit/tests/real/lambert_w_ranges.txt)
and [mpmath point references](../../crates/numkit/tests/lambert_w.txt). They
include adjacent decimals on the 10⁻¹⁰⁰ grid around −1/e, both kinds
of exhaustion, the open zero, extreme exponents and inverse inequalities
at 512 digits. To reproduce the [range references](../../tools/lambert_w_ranges.py)
from the repository root with python-flint 0.9 installed, run

```sh
python3 tools/lambert_w_ranges.py | diff -u crates/numkit/tests/real/lambert_w_ranges.txt -
cargo test --locked --features real,solve --test real lambert::
```
