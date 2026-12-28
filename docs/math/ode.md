# Adaptive decimal initial value problems

With `alloc`, [`ode::solve`](../../crates/numkit/src/ode.rs) advances
y′ = f(t, y) from an initial time and nonempty state toward a target.
Choose a positive first step magnitude. The solver determines the
direction from the times, and clips the last step to the target.
This explicit method is intended for smooth, nonstiff problems.

For `solve`, supply a callback that fills a derivative slice with the
same length as the state. Each call receives a fresh decimal context at the chosen precision.
Incomplete or nonfinite output is an error. Callback errors propagate.
The solver reuses slopes, so the mathematical derivative should depend
only on the time and state. Callbacks can see a rejected trial endpoint
and then a time closer to the start.

## Embedded Runge–Kutta pair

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
system. A time resolution stop before the first trial makes no calls.

Both solvers permit up to 4,096 digits of precision or input and callback
coefficient length and 1,000,000 total attempts. The explicit solver
accepts up to 1,024 components. Attempts include both accepted and
rejected trials. With K completed explicit trials there are 1 + 3K
derivative evaluations for K > 0 and none when K = 0. Storage scales
linearly with the dimension for a fixed working precision in `solve`.

For `solve_stiff`, each trial makes up to three joint callback evaluations
and dense solves. `Solution::evaluations` counts joint calls, including
those before a zero pivot. An attempt costs O(N³) arithmetic operations
and O(N²) decimal storage for dimension N. A zero budget or zero time
span makes no calls in either method. The callback controls its own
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

The endpoint error can exceed the requested local tolerance. Both formulas
can miss rapid variation between stage times, and arithmetic rounding
can affect the estimate. Check convergence at higher precision and
tighter tolerances. For the coupled oscillator x′ = v, v′ = −x, the
tests also compare the state after forward and backward integration
with independent series values for sine and cosine.
