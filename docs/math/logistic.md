# Weighted logistic regression

Use [`fitting::logistic::fit`](../../crates/numkit/src/fitting/logistic.rs)
with the `alloc` feature for a binary outcome. Give each observation its
predictors, a Boolean response and a nonnegative weight. For an intercept
include a column of ones. The quadratic penalty is a vector in the same
column order. Set an entry to zero to leave that coefficient unpenalized.

For example, three successes and one failure at the same predictor can
be represented by two weighted rows. With just an intercept, the best
coefficient is ln(3) and the predicted success probability is 0.75.

```rust
use numkit::{Decimal as D, fitting::logistic::{Observation, fit}, lbfgs};

let rows = [
    Observation { predictors: [D::ONE], success: true, weight: D::from(3) },
    Observation { predictors: [D::ONE], success: false, weight: D::ONE },
];
let model = fit(&rows, [D::ZERO], &[D::ZERO], &lbfgs::Options::default())?;
assert!(matches!(model.optimizer.stop, lbfgs::Stop::Zero | lbfgs::Stop::Tolerance));
let (_, success) = model.probabilities(&[D::ONE])?;
assert!((success - D::new(75, 2)).abs() < D::new(1, 10));
# Ok::<(), numkit::ConversionError>(())
```

## Objective and probability tails

At score η = xᵀβ, write p = 1/(1 + exp(−η)). For a success take s = 1
and y = 1, otherwise s = −1 and y = 0. The optimizer minimizes

```text
D       = 2 Σᵢ wᵢ ln(1 + exp(−sᵢ ηᵢ))
F       = D + Σⱼ λⱼ βⱼ²
∂F/∂βⱼ = 2 Σᵢ wᵢ (pᵢ − yᵢ) xᵢⱼ + 2 λⱼ βⱼ.
```

The weights enter without normalization. Multiplying all the weights by
a constant changes the relative penalty unless the penalties scale with
them. A zero-weight observation is validated and then skipped.

For numerical stability, compute t = exp(−|η|). The two probabilities
are t/(1+t) and 1/(1+t), with the smaller one assigned to success when
η < 0. Use the failure probability with negative sign for p − 1. This
keeps the gradient of a well-classified row even when its predicted
probability rounds to one. Use `ln_1p(t)` for the loss before weighting and
doubling, adding |η| when sη < 0. The [tests](../../crates/numkit/tests/logistic.rs)
check nonzero tails at |η| = 1,000 and the score limit.

Scores are single-rounded dot products. Likelihood operations use 12
extra significant digits. Weighted sums accumulate products of the
rounded terms exactly before final rounding. The report gives the
deviance, penalty and their total as separately rounded values. Neither
the returned probabilities nor the objective and gradient are certified.
Large cancellations in the gradient may still reduce accuracy.

## Stopping and limits

Inspect `optimizer.stop` before using the last accepted coefficients in
`optimizer.point`. With complete separation the unpenalized likelihood
can improve indefinitely even as the gradient tends to zero. A small
computed gradient does not establish a finite or unique solution.
`Limit`, `LineSearch` and `Resolution` expose an exhausted step budget,
a failed line search and loss of numerical resolution, respectively.

The model accepts 1–64 predictors and requires at least one row with
positive weight. Both logistic and Poisson fits validate every row in
order and reserve storage only for positive-weight rows. The historical
`MAX_ROWS` value of 4,096 remains available for source compatibility.
Longer observation slices are supported.

Predictors, weights, penalties and coefficients must
be finite, have at most 4,096 coefficient digits and have an adjusted
exponent in [−8,192, 8,192]. The rounded score must lie in
[−32,768, 32,768]. Each model reduction allows a span of 65,536 decimal
places and 128 occupied exponent bins. Out-of-range initial evaluations
fail. A model range error at a later trial rejects that trial, so the
search can backtrack. Errors in the optimizer itself propagate.

The [L-BFGS options](../../crates/numkit/src/lbfgs.rs) allow 1–4,096
significant digits, 1–32 correction pairs and 1–64 trials per accepted
step. At most 1 + max_iterations × max_line_search optimizer calls and
one additional evaluation for diagnostics are needed. Each evaluation
uses one exponential and one `ln_1p` per active row, and work linear in the
number of rows times columns at fixed arithmetic cost.
