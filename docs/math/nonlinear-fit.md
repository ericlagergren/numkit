# Nonlinear least squares with Levenberg–Marquardt

With `solve`, [`fitting::Options::levenberg_marquardt`](../../crates/numkit/src/fitting.rs)
fits n parameters to m residuals. The callback receives a fresh
nearest-even context and the current parameter vector. It returns
the m residuals r and m rows of the Jacobian J. Row i lists the
partial derivatives of residual i in parameter order. For example,
a residual a bⁱ − yᵢ has row (bⁱ, a i bⁱ⁻¹) for i > 0 and (1, 0)
for i = 0.

The reported objective is the sum of squared residuals. The stopping
test uses the largest absolute component of Jᵀr, the gradient of
**half** that sum. Choose the tolerance and damping for the scales
of your parameters and residuals. There is no automatic column scaling.

| Option | Default | Meaning |
| --- | --- | --- |
| `precision` | 34 | Working digits, at least 1 and within `Context::MAX_PRECISION` |
| `gradient_tolerance` | 10⁻¹² | Nonnegative absolute tolerance |
| `initial_damping` | 0.001 | Positive initial penalty coefficient λ |
| `max_iterations` | 128 | Maximum accepted steps |
| `max_trials` | 32 | Damped solves per iteration, at least 1 |

Use at least one parameter and at least one residual. Input and
callback coefficients may use any finite decimal value. Internal
solver matrices and vectors live on the heap with fallible reservations.
The solver makes
at most 1 + max_iterations × max_trials callback calls. Rejected trials
reuse the current Jacobian. Nonfinite initial data gives an error.
Nonfinite trial coordinates or trial outputs reject that step. An
explicit callback error aborts immediately.

## Linear model and acceptance

At each trial minimize ‖r + Jd‖² + λ‖d‖² over steps d. The augmented
least-squares problem has rows from √λ I with target zero and J with
target −r. The penalty makes this system full column rank in exact
arithmetic, including when J has dependent columns. Begin with the
diagonal block and append one Jacobian row at a time. Givens rotations
eliminate that row, updating the right hand side at the same time.
Each two-term linear combination rounds once. Finish with triangular
back substitution. Each solve costs O(mn² + n²) arithmetic operations
and uses O(mn + n²) stored decimals including the Jacobian.

Add the trial step at working precision. For the resulting displacement
δ and new residuals r′, compute the predicted and actual decreases

```text
P = −2rᵀJδ − ‖Jδ‖²
A = ‖r‖² − ‖r′‖².
```

Compute A in one unbounded [exact product accumulator](../../crates/numkit/src/reduction/big/stream.rs)
before rounding so even an improvement hidden by rounding the two
costs separately can be visible. Compute P similarly after rounding
each component of Jδ.

Require P > 0, A > 0 and A ≥ 0.0001 P at working precision.
Multiply λ by four on rejection or when A < 0.25 P. Divide λ by
four when A ≥ 0.75 P, retaining the current λ if division would
round it to zero. Otherwise keep λ unchanged.

## Interpreting the return value

The report gives the last accepted parameters and residuals, sum of
squares, gradient, damping used on the last trial and separate counts
of steps, solves and evaluations. Inspect the stopping reason.

| Stop | Meaning |
| --- | --- |
| `Zero` | All residual components vanished. |
| `Stationary` | The computed gradient vanished with a nonzero residual. |
| `Tolerance` | All absolute gradient components met the requested tolerance. |
| `Limit` | The accepted step budget ran out. |
| `NoDecrease` | No trial in the final iteration gave enough improvement. |
| `Resolution` | Adding the step changed no coordinate. |

Rank deficiency can make parameters nonunique. A stationary point can
even have a large residual, as when the Jacobian is zero. The report
supplies no rank estimate, uncertainty interval or minimum certificate.

## Verification

The [tests](../../crates/numkit/tests/nonlinear_fit.rs) fit a bⁱ to six
noisy observations. An independent [generator](../../tools/nonlinear_fit.py)
eliminates a analytically, then solves one equation for b with mpmath
1.3.0 at 120 and 200 digits. The test compares both fitted parameters,
the sum of squares and every residual against the
[reference](../../crates/numkit/tests/nonlinear_fit.txt) within 10⁻²⁴.
The 68-digit fit used 14 accepted steps and 21 evaluations, reaching a
sum of squares near 0.00296003153324.

Other cases include Rosenbrock residuals, dependent columns, an
underdetermined fit, an almost singular Jacobian, changes hidden by
rounded costs, nonfinite trials and dimensions past the former caps.

```sh
python3 -B tools/nonlinear_fit.py
cargo test --locked -p numkit --features solve --test nonlinear_fit -- --nocapture
```
