# Adaptive decimal initial value problems

With `alloc`, [`ode::solve`](../../crates/numkit/src/ode.rs),
[`ode::solve_rk45`](../../crates/numkit/src/ode/rk45.rs) and
[`ode::solve_rk78`](../../crates/numkit/src/ode/rk78.rs) advance
y′ = f(t, y) from an initial time and nonempty state toward a target.
Choose a positive first step magnitude. The solver determines the
direction from the times, and clips the last step to the target.
These explicit methods are intended for smooth, nonstiff problems.

For each explicit method, supply a callback that fills a derivative slice with the
same length as the state. Each call receives a fresh decimal context at the chosen precision.
Incomplete or nonfinite output is an error. Callback errors propagate.
The solver reuses slopes, so the mathematical derivative should depend
only on the time and state. Callbacks can see a rejected trial endpoint
and then a time closer to the start.

## Bogacki–Shampine 3(2)

The Bogacki–Shampine 3(2) method takes the following stages with a
signed step h. Products with a vector are componentwise.

    a = f(t, y)
    b = f(t + h/2, y + ha/2)
    c = f(t + 3h/4, y + 3hb/4)
    z = y + h(2a + 3b + 4c)/9
    d = f(t + h, z)

The third-order candidate is z. The embedded second-order formula uses
weights (7, 6, 8, 3)/24. Their absolute difference is estimated directly
without subtracting two nearby states.

    error = |h (6(b − a) + 8(c − a) − 9(d − a))/72|
    scale = absolute_tolerance + relative_tolerance × max(|y|, |z|)

Choose a positive absolute tolerance for components near zero and a
nonnegative relative tolerance for larger components. Divide each error
estimate by its own scale and take the largest ratio. The final division
rounds upward. The other calculations use nearest rounding with even ties.
A ratio above one rejects the trial and halves the step. After an accepted
step the next magnitude doubles if the ratio was at most 0.1.
The solver reuses d after acceptance or a after rejection.

## Dormand–Prince 5(4)

`solve_rk45` accepts the fifth-order formula and estimates local error
with the embedded fourth-order formula. It takes the same arguments
and returns the same `Solution` as `solve`. For a signed step h and
k₁ = f(t,y), each remaining stage uses

    kᵢ = f(t + cᵢ h, y + h Σⱼ wᵢⱼ kⱼ / dᵢ).

The rows below use the Dormand–Prince pair from J. R. Dormand and
P. J. Prince, *A family of embedded Runge-Kutta formulae* (1980).
Each list gives coefficients in order starting with k₁.

| Stage | cᵢ | dᵢ | Integer weights wᵢⱼ |
| ---: | ---: | ---: | --- |
| 2 | 1/5 | 5 | 1 |
| 3 | 3/10 | 40 | 3, 9 |
| 4 | 4/5 | 45 | 44, −168, 160 |
| 5 | 8/9 | 6561 | 19372, −76080, 64448, −1908 |
| 6 | 1 | 167904 | 477901, −1806240, 1495424, 46746, −45927 |
| 7 | 1 | 142464 | 12985, 0, 64000, 92750, −45927, 18656 |

Check the distinct stage times for strict order before calling the
derivative. The two calls at the clipped endpoint usually see different
states. Accept the state used for k₇ when the error test passes and
no nonzero final component increment has been lost. Its derivative is
the starting derivative of the next step (first same as last, FSAL).
A retry retains k₁ and recomputes k₂ through k₇.

Compute the absolute embedded difference per component with the
weights of order five minus those of order four.

    error = |h (26341 k₁ − 90880 k₃ + 790230 k₄ − 1086939 k₅
                + 895488 k₆ − 534240 k₇) / 21369600|

For each stage and error row, accumulate the integer-weighted products
exactly with `DecimalDot`. Skip zero products. The remaining products
must span at most 12,288 decimal places from the finest exponent through
the highest adjusted exponent, inclusive. Finalize the numerator exactly,
then round its product with h divided by the common denominator once.
The addition to the state rounds separately. A span failure or an exact
numerator outside the decimal exponent range gives `ConversionError::Range`.
This procedure retains cancellation even when two rounded estimates of
the state would coincide.

Use the same component scales and upward-rounded maximum ratio as
`solve`. Reject and halve the step for a ratio above one. The leading
embedded difference on smooth problems is of order h⁵, so double
the next magnitude only for ratios at most 1/32. The estimate can
miss arithmetic error, unresolved variation and global accumulation.
For stiff equations small tolerances can exhaust the explicit solver's
budget before the first step is accepted.

The [RK45 tests](../../crates/numkit/tests/rk45.rs) check every state
for y′ = t⁴, y(0) = 0 and h = ±9. Exact substitution gives y(h) = h⁵/5
and an error estimate |71 h⁵/270000| = 15.5277. With absolute tolerance
one and no relative tolerance, one rejection and two accepted half steps
reach the endpoint in 19 calls. The same tests check growth at the exact
threshold, endpoint reuse on y′ = y, convergence, a coupled oscillator,
stiff decay, resolution, invalid inputs and failed callbacks.

## Terminal events on RK45 trajectories

[`solve_rk45_until`](../../crates/numkit/src/ode/event.rs) takes an
`EventOptions` and a scalar event function g(t,y). It samples the initial
point once, even at zero span or zero attempt budget. It then samples
each accepted endpoint once, including the target. Internal stages
and rejected trials never trigger events. The function receives a fresh
working context at every call and must be continuous and deterministic
along the numerical trajectory.

* `Rising` detects a negative sample followed by a nonnegative one.
* `Falling` detects a positive sample followed by a nonpositive one.
* `Any` also detects an initial zero. A directional filter ignores
  leaving zero, including at the initial point.

The directions refer to the order of integration, so a crossing can
be rising forward and falling backward. A zero at the accepted target
with the requested direction counts as an event.

For a strict sign change the solver bisects the time interval, computing
states from the original accepted step. Let a and b be its endpoint
times, with states yₐ and yᵦ and derivatives fₐ and fᵦ. The cubic Hermite
interpolant uses the already computed starting and final slopes. At each
probe take the nearer endpoint as a, exchanging states and slopes and
negating the signed step h if needed.

    r = (t − a) / h
    u = 1 − r
    y(t) ≈ yₐ + r [r (3 − 2r) (yᵦ − yₐ) + h (u² fₐ − ru fᵦ)]

Inspect `EventReport::outcome`. `Integration(solution)` means no matching
transition was seen. Check `solution.stop` for the reason. `Event(hit)`
includes the full crossing trial and two samples sorted by **increasing
time**, even in reverse. A hit at the initial time has no trial.

| Status | Interpretation |
| --- | --- |
| `Zero` | The event function returned zero. Both samples are that point. |
| `Bracketed` | Opposite signs and a time span at most `time_tolerance`, checked with upward rounding. |
| `Limit` | The bisection budget ran out with a wider sign bracket. |
| `Resolution` | Time or interpolation precision prevented another midpoint sample. |

The last two statuses report an unresolved transition. A bracket on
the interpolated solution gives no guaranteed error in the true event
time. Tangencies and multiple roots in one step can be missed. Even the
first observed sign change can contain several crossings. Use a positive
`max_step` to cap the distance between accepted times, and repeat at
smaller caps to check sensitivity. For example, the
[tests](../../crates/numkit/tests/rk45_events.rs) show that the event
(t − 0.25)(t − 0.75) goes unseen in a single step from 0 to 1. Capping
the step at 0.25 detects the first zero.

Derivative counts include the full crossing step. Bisection adds no
derivative calls. Event calls total one plus the number of accepted
steps plus the number of midpoint probes. Set `max_bisections` to any
`u32` value. Zero permits reporting the original bracket. For example,
the event t − 10⁻¹³⁰⁰ on [0, 1] remains to the left of every midpoint
needed to reach a width of 10⁻¹²³⁴. This takes 4,100 bisections because
2⁴⁰⁹⁹ < 10¹²³⁴ < 2⁴¹⁰⁰. The [test](../../crates/numkit/tests/rk45_events.rs)
checks the bracket and counts 4,102 event calls, including both endpoints.

## Fehlberg 8(7)

**For a derivative depending only on time, the embedded difference is
always zero.** For example, for y′ = t⁸ on [0,1] starting at zero,
the single-step result in exact arithmetic is 4321/38880. The true
integral is 1/9, giving an error of 1/38880. The estimate remains zero
even if the requested tolerance is 10⁻³⁰. Use a separate quadrature rule
or limit steps by splitting the interval and passing the accepted state
to the next call. Check `Stop::Reached` after each call and repeat with
finer intervals. In this example two half steps reduce the error by a
factor of 256 in exact arithmetic. The initial step alone cannot enforce
a maximum since the solver can grow it.

`solve_rk78` uses Fehlberg's thirteen-stage pair from NASA TR R-287
(1968). It shares the [embedded solver loop](../../crates/numkit/src/ode/embedded.rs)
with Dormand–Prince, including component scaling, endpoint clipping,
validation and the 12,288-place bound on nonzero products per row.
The callback visits nodes in this order, as fractions of the signed step.

    0, 2/27, 1/9, 1/6, 5/12, 1/2, 5/6, 1/6, 2/3, 1/3, 1, 0, 1

Check the distinct nodes for strict order before the trial. Callback
times can reverse direction within a trial. Calls at the same time
generally have different states. In particular k₁₂ is evaluated at the
starting time and k₁₃ at the same time as k₁₁. This accounts for the
zero estimate when the derivative depends only on time.

    S = 272 k₆ + 216 (k₇ + k₈) + 27 (k₉ + k₁₀)
    eighth-order state = y + h (S + 41 (k₁₂ + k₁₃)) / 840
    seventh-order state = y + h (S + 41 (k₁ + k₁₁)) / 840
    error = |41 h (k₁₂ + k₁₃ − k₁ − k₁₁) / 840|

Compute the difference directly. Accept the eighth-order update for
ratios at most one when no nonzero increment vanishes. For larger
ratios reject and halve. The leading embedded difference on a smooth
system scales as h⁸, so allow doubling at a ratio at most 1/256.
After acceptance, recompute the starting derivative because neither
endpoint stage uses the accepted state. A retry reuses only k₁.

The [generator](../../tools/rk78.py) checks the rational tableau using
all rooted trees with at most eight vertices. For a tree T with child
trees U, let γ(T) = |T| ∏ γ(U). Compute the stage weights and compare
the final weighted sum against the exact solution coefficient.

    Fᵢ(T) = ∏ over U of (Σⱼ aᵢⱼ Fⱼ(U))
    Σᵢ bᵢ Fᵢ(T) = 1 / γ(T)

An empty product is one. The accepted weights satisfy all 200 conditions.
The embedded weights satisfy the 85 through order seven and fail 40 of
the 115 at order eight. The [tests](../../crates/numkit/tests/rk78.rs)
compare all stage times and states, final values and errors against
[rational traces](../../crates/numkit/tests/rk78.txt) for y′ = y and
y′ = t + y² in both directions. Regenerate from the repository root.

```sh
python3 -B tools/rk78.py | diff -u crates/numkit/tests/rk78.txt -
cargo test --locked -p numkit --features alloc --test ode --test stiff --test rk45 --test rk78
```

## Stiff systems with a supplied Jacobian

For 1 to 16 components, [`ode::solve_stiff`](../../crates/numkit/src/ode/stiff.rs)
uses linearly implicit Euler steps with a dense Jacobian. The callback
receives a fresh context, time, state, derivative array and N × N array.
Fill every derivative and Jacobian entry, including zeros. Row i,
column j contains ∂fᵢ/∂yⱼ. Repeated calls at the same arguments must agree.

A substep from (t, y) to time s = t + h starts from the backward Euler
equation Δ = h f(s, y + Δ). Linearize its right hand side once in the
state. Both callback outputs use the proposed **end time** and the
**starting state**, including for time-dependent forcing.

    (I − h J(s, y)) Δ = h f(s, y)
    next state = y + Δ

Partial row pivoting solves this system. Each trial computes a full
increment Δ and then two half steps Δ₁ and Δ₂, recomputing the derivative
and Jacobian each time. The second half starts from y + Δ₁. The method
accepts the result of the two half steps, with the same component scales
and step controls as the explicit solver. The estimated local error is
|Δ₁ + Δ₂ − Δ|. The three computed increments are accumulated exactly
before rounding their difference once. This avoids subtracting two large
rounded states. Rounding a midpoint can make the two represented
substeps slightly unequal, so the solver uses their actual widths.

For smooth solutions the method is first order. The two-half-step local
error has the same leading magnitude as the difference from the full step.
For y′ = λy and z = hλ, a single step multiplies the state by 1/(1 − z).
Two equal half steps multiply by 1/(1 − z/2)². Its modulus is at most
one for Re(z) ≤ 0 and tends to zero as |z| grows there. This L-stability
statement concerns the scalar test equation in exact arithmetic. Rapid
transients, ill-conditioned linear solves, inaccurate Jacobians and
rounding can all make the local estimate unreliable.

The [tests](../../crates/numkit/tests/stiff.rs) include decay rates up to
10⁹, an exact moving equilibrium, row swaps, nonlinear convergence,
singular systems, and forward and backward clipping.

## Variable-step backward differentiation

[`solve_bdf2`](../../crates/numkit/src/ode/bdf.rs) handles one to 16
components with the same joint derivative and dense Jacobian callback.
Each evaluation uses a fresh context, the proposed end time and the
**current Newton iterate**. Fill every output, including zeros.

Start by solving backward Euler over one full interval and then over
the two intervals on either side of its rounded midpoint. Use the
actual signed widths of the two substeps. Compare both solutions at
the endpoint and retain the two-substep result on acceptance. This
startup gives second-order accuracy at the first endpoint for smooth
problems as the initial step tends to zero.

Let p and y be the two latest accepted states at times t − k and t.
For the next endpoint s = t + h, interpolate the quadratic through p,
y and the unknown state z. Its derivative at s is

    (z − y)/h + h/(h+k) × [(z − y)/h − (y − p)/k].

Equating this to f(s,z) and multiplying by hk(h+k) gives the
variable-step second-order backward differentiation formula.

    A(z − y) − B(y − p) = C f(s,z)
    A = k(2h + k),  B = h²,  C = hk(h+k)

Use the actual gaps between represented times, including when
integrating backward. The two widths have the same sign. With
r = h/k the history multiplier B/A is r²/(1 + 2r). On the test
equation y′ = 0 this multiplies the previous difference between
successive states. For 0 < r ≤ 2 it is at most 4/5. Round proposed
interior times toward the current time, clip to the exact target
when within the requested width and check this ratio bound again
when forming the coefficients.

### Implicit solves

Backward Euler has A = 1, B = 0 and C = h. Both equations use the
[same Newton iteration](../../crates/numkit/src/ode/bdf/newton.rs).
Start at y, evaluate f and its Jacobian J at (s,z), and form

    R = A(z − y) − B(y − p) − C f(s,z)
    (A I − C J) δ = −R.

The solver uses partial row pivoting. It computes the residual of the
represented callback values using exact sums of products. At each new
iterate the residual and Jacobian are recomputed, including after the
last permitted correction. Even at an exact zero residual the solver
checks for a zero pivot. Unless the initial residual vanishes, take
at least one update z ← z + δ. To accept an iterate require, for
each component i,

    max(|Rᵢ|/A, |δᵢ|) ≤ (absolute_tolerance
        + relative_tolerance × max(|yᵢ|, |zᵢ|)) / 16.

The normalized residual rounds upward and the threshold downward.
The correction comes from a working-precision solve. These tests do
not certify existence, uniqueness, conditioning or distance to a true
solution. An inaccurate Jacobian or a distant initial guess can also
cause failure or convergence to an unintended root.

### Local control and limits

Every trial compares the candidate to a separate full backward Euler
solution with the same starting state and endpoint. The absolute
difference of the represented states rounds upward. Scale each
component as in `solve`. This compares to a first-order formula whose
local error is typically of order h² on smooth problems. A ratio above
one rejects and halves the step. A ratio at most 1/4 permits doubling.
This estimate can miss global error and abrupt variation. For example,
on stiff decay the BDF2 approximation can change sign even when the
true solution remains positive.

Only acceptance changes the history. `BdfReport::singular` counts trials
rejected for a zero pivot, `nonconverged` those exhausting a Newton
budget. Either failure halves the step and clears `solution.last`.
An unresolved time or a lost Newton update gives `Stop::Resolution`.
Inspect `solution.stop` before using the result at the requested time.

The correction budget M can be any positive `u32` value. Each trial
costs at most 3(M + 1) joint callbacks and dense solves during startup
or 2(M + 1) afterward. The inclusive Newton loop checks the initial
point and each updated iterate, including the last, without computing
M + 1 in a `u32`. The dimension is checked before reserving square
workspaces. The 4,096-digit limit also applies to exact time gaps.
Equation coefficients and their intermediate results are limited to
16,384 digits. Within each residual component nonzero products must
span at most 20,480 decimal places, counting canceled terms. Range,
arithmetic and callback failures propagate to the caller.

The [tests](../../crates/numkit/tests/bdf2.rs) include y′ = t from
zero with absolute tolerance 2. Accepted widths 1, 2 and 1/2 give
states 3/4, 99/20 and 79/12 in exact arithmetic. Negating every width
produces the same states. Other tests check retries, singular startup,
nonlinear convergence, row swaps, stiff decay and the ratio bound where
nearest rounding would make the represented step too large. For the
initial value 10²⁴ and y′ = −y², the first unit step requires solving
z² + z = 10²⁴. The test exhausts 32 corrections. With 64 it reaches
the local error estimate and rejects the step on that basis.

## Reading the result

`Solution::state` belongs to `Solution::time`, the last accepted point.
Only `Stop::Reached` indicates arrival at the target. `Stop::Limit`
indicates exhaustion of the attempt budget. `Stop::Resolution` means the
solver could no longer form strictly ordered stage times, or a nonzero
increment vanished when added to a component on an otherwise acceptable
trial. In the latter case the trial counts as rejected. The optional
`last` record describes the last completed trial, including a rejected
one. A zero pivot in a stiff trial rejects that trial, halves the step
and clears `last` because no error estimate was available. A zero pivot
in the rounded system alone does not establish the rank of the exact
system. A time resolution stop before the first trial makes no derivative calls.

All solvers permit up to 4,096 digits of precision or input and callback
coefficient length. All explicit solvers accept up to 1,024 components.

Choose practical budgets. The historical constants `Options::MAX_ATTEMPTS`,
`EventOptions::MAX_BISECTIONS` and `BdfReport::MAX_NEWTON` remain for
compatibility. They no longer constrain a caller's request.
`max_attempts` accepts any `u32` value. Each completed trial increments
one of the accepted or rejected counts. Their sum fits because no trial
starts after exhausting the budget. Singular and nonconvergent trial
counts are subsets of the rejected count.

Callback counts can grow faster than trial counts. Each solver checks
the actual count before invoking a derivative or joint Jacobian callback.
Event evaluations have a separate count. An invocation that would
exceed `u32::MAX` returns `ConversionError::Range` before entering user
code. Use wider arithmetic when computing theoretical call bounds.

With K > 0 completed trials, `solve` uses 1 + 3K
derivative evaluations and `solve_rk45` uses 1 + 6K. For `solve_rk78`
each new step uses 13 calls and each retry uses 12, giving 12K plus
the accepted count and one more if the last completed trial was rejected.
No explicit solver calls the derivative for K = 0. Storage scales
linearly with the dimension for fixed working precision.

For `solve_stiff`, each trial makes up to three joint callback evaluations
and dense solves. `Solution::evaluations` counts joint calls, including
those before a zero pivot. An attempt costs O(N³) arithmetic operations
and O(N²) decimal storage for dimension N. A zero budget or zero time
span makes no derivative calls in any method. The callback controls its own
work. Arithmetic overflow, underflow or exhausted storage can cause a
range error.

## Reference problems

The [tests](../../crates/numkit/tests/ode.rs) check y′ = 3t² from
y(0) = 0 to t = 1. The third-order answer is exact on the tested grid.
The embedded difference is h³/8. At absolute tolerance 0.1, one trial
of length one is rejected and two half steps are accepted. The total is
ten calls, and the first rejection leaves y(0) unchanged.

For y′ = y with y(0) = 1, compare the endpoint at t = 1 with e computed
using Python decimal at 44 digits. The following runs used 32 significant
digits, an initial step of one, zero relative tolerance and a 2,000
attempt budget.

| Absolute tolerance | Accepted | Rejected | Evaluations | Last error estimate | Actual endpoint error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1e−4 | 9 | 4 | 40 | 1.38e−5 | 1.78e−4 |
| 1e−6 | 50 | 6 | 169 | 2.16e−7 | 1.71e−6 |
| 1e−8 | 256 | 8 | 793 | 3.38e−9 | 6.73e−9 |

The endpoint error can exceed the requested local tolerance. All formulas
can miss rapid variation between stage times, and arithmetic rounding
can affect the estimate. Check convergence at higher precision and
tighter tolerances. For the coupled oscillator x′ = v, v′ = −x, the
tests also compare the state after forward and backward integration
with independent series values for sine and cosine.
