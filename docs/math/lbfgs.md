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

## Logarithmic barriers

Use [`BarrierOptions::minimize`](../../crates/numkit/src/lbfgs/bounded/barrier.rs)
for smooth nonlinear inequalities c(x) ≤ 0 and finite coordinate bounds.
The initial point **after projection onto the box** must have every
cᵢ < 0. An active coordinate bound is allowed. Supply the objective,
gradient and a fixed list of (cᵢ, ∇cᵢ) pairs at once. The solver checks
the returned values in working arithmetic. It has no equality rows or
phase for finding a strictly feasible starting point.

The callback may see boundary and exterior probes. At a trial, the
method rejects a nonnegative constraint (including either sign of zero)
or a nonfinite callback value before evaluating logarithms. At the
initial point and on accepted-point rechecks, these cases return
`Invalid` or `NonFinite`, respectively. Explicit callback errors,
input limits and arithmetic failures abort the solve. A rounded zero
multiplier or weight and underflow in barrier arithmetic give `Range`.

### Central path and residuals

Given a positive weight τ, minimize

```text
F(x) = f(x) − τ ∑ᵢ ln(−cᵢ(x)).
```

The gradient is ∇f + ∑ᵢ μᵢ ∇cᵢ with μᵢ = τ/(−cᵢ). Each component
uses an exact sum of products of the represented derivatives and
multipliers, rounded once with the same 65,536-place span limit as the
box solver. Start each inner
[box solve](#finite-box-constraints) with a fresh L-BFGS history at
the last returned point. After an inner stationarity exit, reduce τ
by a factor of ten if another solve is needed. Each inner solve starts
with one callback and ends with one fresh recheck of the accepted point.
A rejected trial never supplies the reported sample.

At initialization and after each solve, report the unpenalized objective
and gradient, signed c, multipliers and current τ at that same point.
The reported feasibility violation is zero. Check both the infinity norm
of the projected gradient x − project(x − ∇F) and the largest absolute
μᵢ cᵢ against the absolute tolerance. Compute the products using the
represented μᵢ and cᵢ. Their magnitudes can differ from τ after rounding.
An empty family has zero complementarity.

`Tolerance` requires both numerical tests. Otherwise, a failed inner
solve returns `Inner(reason)`, and exhausting the number of allowed
solves gives `OuterLimit`. With a zero outer budget, evaluate the projected
start once. Inspect `inner_stop` for the last inner status on any exit.
A successful first-order test does not prove a minimum, global
feasibility or a bound on the optimal value.

### Settings and scaling

The tolerance defaults to 10⁻¹⁰, the starting weight to 1 (maximum 10⁶⁴)
and the outer iteration count to 32 (maximum 256). Each inner solve
allows at most 4,096 steps. The inner defaults are those of `Options`
with 64 line-search trials to allow short steps near the boundary.
At most 32 rows and 64 coordinates are supported, with the same
coefficient and dot-product limits as the box solver. The callback
bound is 1 + max_outer_iterations × (2 + inner.max_iterations ×
inner.max_line_search). Besides the bounded solver and callback, each
trial uses one logarithm per row and O(nk) work and storage for
n variables and k inequalities.

Rescaling f changes its balance with τ. Positive row scaling changes
the multipliers inversely and ideally adds a constant to F, but can
still affect rounding and the observed decrease. A small slack amplifies
error in μ and may require more precision or more backtracking. When
the inner stationarity tolerance exceeds the outer target, reducing τ
alone may never satisfy both tests.

The [tests](../../crates/numkit/tests/lbfgs_barrier.rs) check the exact
central path x(τ) = 1 − τ for minimizing −x subject to x ≤ 1, the
limiting solution (3/5, 4/5) of a disk problem, active bounds,
rounded complementarity, rejected exterior probes and budget exits.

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
