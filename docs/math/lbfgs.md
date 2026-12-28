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

## Finite box constraints

Use [`Options::minimize_bounded`](../../crates/numkit/src/lbfgs/bounded.rs)
for a smooth objective on a closed box. Supply finite lower and upper
coordinate arrays and the same objective and gradient callback. Equal
bounds fix a variable. The solver projects the start before evaluation
and clips every trial to the original bounds. A bound may have more
digits than the working precision. A hit uses its supplied value.

This L-BFGS-B variant uses a generalized Cauchy point, an iterative
subspace solve, and Armijo backtracking. The same limits on input
precision, memory, dot-product span and callbacks apply. A bound
distance or positive breakpoint outside the supported arithmetic
range can fail the solve. The [report](../../crates/numkit/src/lbfgs/bounded.rs)
includes the raw gradient and the signed projected gradient

```text
x − project(x − g) = clip(g, x − upper, x − lower).
```

Clipping directly avoids losing small gradients by subtracting x twice.
The infinity norm of this vector governs `Zero` and `Tolerance`. At a
lower bound a positive gradient is stationary in that coordinate, as
is a negative gradient at an upper bound. A fixed coordinate contributes
zero regardless of its gradient. This is a computed first-order test.

### Local quadratic model

Rebuild the limited-memory Hessian B starting at (yᵀy)/(sᵀy) times
the identity using the newest pair, or the identity with no history.
For each retained pair from oldest to newest, store w = Bs and update
B by adding yyᵀ/(sᵀy) − wwᵀ/(sᵀw). These vectors allow products with B
without storing an n × n matrix. If a positive pivot or descent
direction is lost, clear the history and retry once with the identity.

Follow the projected path project(x − tg). Its breakpoints are the
positive times at which free directions hit bounds. Sort the times,
freezing all simultaneous hits together. On each segment with current
displacement s and direction d, the model's derivative starts at
gᵀd + sᵀBd and increases at rate dᵀBd. Stop at the first minimum,
including a kink with nonnegative right derivative. This gives the
generalized Cauchy point z.

On the free coordinates F strictly between bounds at z, use conjugate
gradients to solve B_FF p_F = −(g + B(z − x))_F with the other entries of
p zero. Stop after at most |F| steps, on zero residual or on nonpositive
curvature. Truncate p at the first bound. Keep the correction only if
it improves the computed quadratic model and preserves descent.

Try the resulting point, then halve the trial length on rejection.
For the rounded displacement Δ from x, require gᵀΔ < 0, strict objective
decrease and f(x + Δ) − f(x) ≤ 0.0001 gᵀΔ. This permits steps to a
boundary minimum with nonzero directional derivative. Retain only
positive-curvature pairs, as above.

Apart from callbacks, rebuilding B costs O(nm²) decimal operations.
For n coordinates and m retained pairs, the path and subspace solve
use O(n²(m+1)) operations. Each trial takes O(n) additional work.
Storage is O(n(m+1)) decimal values.

## Nonlinear constraints

Use [`AugmentedOptions::minimize`](../../crates/numkit/src/lbfgs/bounded/augmented.rs)
to add smooth equalities h(x) = 0 and inequalities c(x) ≤ 0 to a finite
box. A single callback returns the objective, its gradient, and two
lists of (value, gradient) rows. Keep the ordering and sizes fixed.
The initial point and all trials stay in the box. The callback must
also work at points that violate the nonlinear constraints.

### Outer steps

The Powell–Hestenes–Rockafellar method starts from the projected input
and zero multipliers. Given multipliers λ, μ and penalty ρ > 0, each
outer step starts a fresh bounded L-BFGS solve at the current point.
The objective of this inner problem is

```text
f(x) + λᵀh + ρ ‖h‖²/2 + (‖max(0, μ + ρ c)‖² − ‖μ‖²)/(2ρ).
```

At each trial, form λ′ = λ + ρ h and μ′ = max(0, μ + ρ c) componentwise.
Use ∇f + J_hᵀλ′ + J_cᵀμ′ as the inner gradient. For both the inner gradient
and the stationarity test, sum each objective derivative and its weighted
constraint derivatives exactly before rounding once. These dot products
have the same 65,536-place span limit as the bounded solver.

For each active inequality the change in the squared terms divided by
2ρ is cᵢ(μᵢ + μ′ᵢ)/2. An inactive row contributes the constant −μᵢ²/(2ρ).
Each equality adds hᵢ(λᵢ + λ′ᵢ)/2. These forms avoid subtracting close
squares.

Reevaluate the original callback at the returned point and commit
the multiplier update there, even if the inner solve stopped early.
The report includes the original objective, gradient, signed constraint
values, multipliers and three residuals at that point.

| Residual | Computation |
| --- | --- |
| Feasibility | max(‖h‖∞, ‖max(0, c)‖∞) |
| Stationarity | ‖x − project(x − ∇L)‖∞ for L = f + λᵀh + μᵀc with the updated multipliers |
| Complementarity | maxᵢ abs(μᵢ cᵢ) |

An empty family contributes zero. `Tolerance` requires all three residuals
to meet the absolute tolerance (default 10⁻¹⁰), including at the initial
point. These are numerical first-order checks. Scaling the objective or
constraints affects the test, and a small residual cannot certify a
minimum. Failure to converge does not establish infeasibility.

### Limits and reports

Allow at most 32 constraints total, 256 outer iterations (default 32)
and 4,096 inner steps per solve. The box limits also apply to settings,
values and derivatives. The initial penalty defaults to 10 and must be
positive and at most the cap (default 10²⁰, maximum 10⁶⁴).
When the feasibility residual still exceeds tolerance and has failed to
halve from the previous point, multiply the next penalty by ten up to
the cap. The reported penalty is the last one used.

If the tolerance test fails, `Inner(reason)` reports an incomplete
bounded solve. Otherwise exhausting the outer budget gives `OuterLimit`,
including the case of zero steps and a single initial evaluation.
`PenaltyLimit` means that an increase was needed for another solve
but the penalty was already at its cap. Inspect all residuals even
when a budget ran out.

Each solve includes one starting evaluation, up to
`inner.max_iterations × inner.max_line_search` trials, and a final
recheck. The initial projected start costs one more evaluation overall.
No outer step is retried. Constraint processing adds O(nk) arithmetic
and storage per evaluation for n coordinates and k rows, excluding the
work of the callback. Arithmetic limits and callback errors propagate.
A nonfinite callback result rejects a trial or fails the solve at an
accepted point.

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
python3 -B tools/lbfgs_bounded.py
cargo test --locked -p numkit --features alloc --test lbfgs --test lbfgs_bounded --test lbfgs_augmented
```

The [box generator](../../tools/lbfgs_bounded.py) forms dense Hessians
with exact fractions and solves the free block by elimination.
The [bounded tests](../../crates/numkit/tests/lbfgs_bounded.rs) compare
six steps against the [reference](../../crates/numkit/tests/lbfgs_bounded.txt)
and check the active solution (15/19, 16/19, −1, 1), coincident
breakpoints, truncation, callback isolation and stopping budgets.

The [augmented tests](../../crates/numkit/tests/lbfgs_augmented.rs)
check each of eight multiplier updates for a scalar equality against
the exact recurrence, a disk with both active and inactive inequalities,
a nonlinear equality, an active lower bound and unsuccessful exits.
