# Limited-memory BFGS

With `alloc`, [`lbfgs::Options::minimize`](../../crates/numkit/src/lbfgs.rs)
estimates a local minimum of a smooth unconstrained scalar function.
Supply a point of 1 through 64 decimal coordinates and a callback that
returns the objective and gradient together. Each evaluation receives
a fresh nearest-even context. The initial coordinates are passed as
supplied. Subsequent coordinates round in the working precision.

| Option | Default | Meaning |
| --- | --- | --- |
| `precision` | 34 | Working digits, 1 through 4,096 |
| `gradient_tolerance` | 10⁻¹² | Absolute tolerance for every gradient component |
| `history` | 8 | Number of recent curvature pairs, 1 through 32 |
| `max_iterations` | 128 | Maximum accepted steps |
| `max_line_search` | 32 | Trials per iteration, 1 through 64 |

The start, tolerance, objective and gradient components must each have
at most 4,096 coefficient digits. A nonfinite initial evaluation is an
error. At a trial point nonfinite coordinates or callback values cause
the search to shorten the step. Explicit callback errors always abort.
The search makes at most 1 + max_iterations × max_line_search calls.

## Direction

Let g be the current gradient. Each retained pair consists of s, the
difference of accepted coordinates, and y, the corresponding gradient
change. Keep a pair only when sᵀy and yᵀy are positive. Discard the
oldest on reaching capacity.

To apply the inverse Hessian approximation, start with q = g. Walk
backwards through the pairs, recording α = sᵀq / (sᵀy) before updating
q ← q − αy. Then scale q by (sᵀy)/(yᵀy) from the newest pair. Walk
forward, updating q ← q + s(α − yᵀq / (sᵀy)) using each saved α.
Use d = −q as the direction. With no history this gives −g. Clear
the history and retry with −g if the computed initial slope is
nonnegative.

The recursion uses O(nm) arithmetic operations and stored decimals for
n variables and m pairs. Inner products use [`DecimalDot`](../../crates/numkit/src/reduction/big/stream.rs)
with a 65,536-place span limit and a single rounding. Vector updates use
fused multiply-add. Arithmetic limits can still fail the search.

## Step length

Try length a = 1, except that with empty history the first length is
1/max(1, ‖g‖∞). Set h = gᵀd < 0. Accept only strict objective decrease
and both computed strong Wolfe conditions

```text
f(x + ad) − f(x) ≤ 0.0001 a h
|g(x + ad)ᵀd| ≤ 0.9 |h|.
```

If the trial improves on the current lower endpoint and provides enough
decrease but the slope is still too negative, raise the lower endpoint.
Otherwise a rejected trial sets the upper endpoint. Double the length
until an upper endpoint exists and bisect thereafter. Trial points and
tests use the working precision. Rounding can obscure both progress
and curvature.

## Report

Inspect the last accepted point, its cached value and gradient, the
accepted iteration count, callback count and stopping reason. A failed
line search leaves the previous point intact even when a rejected trial
has a smaller objective.

| Stop | Meaning |
| --- | --- |
| `Zero` | All gradient components are zero. |
| `Tolerance` | The largest absolute gradient meets the requested tolerance. |
| `Limit` | The accepted iteration budget was exhausted. |
| `LineSearch` | No acceptable step was found within the trial budget. |
| `Resolution` | The working precision failed to distinguish a descent slope, new coordinates or a new step length. |

A small computed gradient cannot distinguish a local minimum from a
maximum, saddle point or rounding artifact. Check the scale of each
coordinate and gradient component before interpreting the tolerance.

## Verification

The [generator](../../tools/lbfgs.py) constructs a full inverse Hessian
matrix from the two newest pairs using exact Python fractions. For a
coupled three-variable quadratic the [tests](../../crates/numkit/tests/lbfgs.rs)
compare all coordinates, objective and gradient against six
[reference steps](../../crates/numkit/tests/lbfgs.txt), including after
history eviction. Separate cases force rejection by each Wolfe condition.

For Rosenbrock's function (1−x)² + 100(y−x²)² starting at (−1.2, 1),
52 digits and a gradient tolerance of 10⁻²¹ gave 42 accepted steps
and 57 evaluations. The objective reached about 1.55 × 10⁻⁵⁰ and both
coordinates were within 10⁻¹⁸ of one. Counts depend on the callback
and options.

```sh
python3 -B tools/lbfgs.py
cargo test --locked -p numkit --features alloc --test lbfgs -- --nocapture
```
