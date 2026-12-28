# Poisson regression with exposure

Use [`fitting::poisson`](../../crates/numkit/src/fitting/poisson.rs) with
`alloc` for event counts observed over known positive exposures. For
example, a service that recorded no incidents in one hour and eight in
each of two 1.5-hour windows had 16 incidents over four hours. A model
with a single unpenalized intercept estimates a rate of four per hour.

```rust
use numkit::{Decimal as D, fitting::poisson::{Observation, fit}, lbfgs};

let rows = [
    Observation {
        predictors: [D::ONE], count: 0, exposure: D::ONE, weight: D::ONE,
    },
    Observation {
        predictors: [D::ONE], count: 8, exposure: D::new(15, 1), weight: D::from(2),
    },
];
let model = fit(&rows, [D::ZERO], &[D::ZERO], &lbfgs::Options::default())?;
assert!(matches!(model.optimizer.stop, lbfgs::Stop::Tolerance | lbfgs::Stop::Zero));
let predicted = model.mean(&[D::ONE], &D::from(2))?;
assert!((predicted - D::from(8)).abs() < D::new(1, 10));
# Ok::<(), numkit::ConversionError>(())
```

The exposure scales the predicted count. The weight multiplies the
observation's contribution to the objective. Design columns, start values
and per-column quadratic penalties all use the same order. Include a
column of ones and a zero penalty on it for an unpenalized intercept.

## Objective and numerical method

For count y and linear predictor η = xᵀβ compute the mean μ = exposure ×
exp(η). The expected count in a unit exposure is the fitted rate. The
model uses a Poisson log link and minimizes

```text
D       = 2 Σᵢ wᵢ (μᵢ − yᵢ + yᵢ ln(yᵢ/μᵢ))
F       = D + Σⱼ λⱼ βⱼ²
∂F/∂βⱼ = 2 Σᵢ wᵢ (μᵢ − yᵢ) xᵢⱼ + 2 λⱼ βⱼ.
```

For y = 0 the summand inside the deviance parentheses is μ. For positive
y, cache ln(exposure/y) once, using `ln_1p((exposure − y)/y)` near equal
inputs to preserve the small difference. Add this offset to η to obtain
r = ln(μ/y). The half-deviance per unit weight is y(exp(r) − 1 − r).

For |r| > 1/4 use `exp_m1`. At smaller magnitudes sum the series starting
at r²/2, and recover exp(r) − 1 by adding r. Each next term has magnitude
at most 1/12 of its predecessor. Stop when the guarded sum no longer
changes or after adding p + 3 terms to the quadratic, where p is the
working precision including 12 guard digits. For the full term budget,
the omitted exact tail is bounded by (r²/2) × 12⁻⁽ᵖ⁺⁴⁾ × 12/11. This
estimate excludes rounding and early stopping. Severe cancellation
between η and the cached offset can cost relative accuracy, including
a computed zero. Neither fits nor predictions are certified.

The [tests](../../crates/numkit/tests/poisson.rs) include a 750-digit
reference for a fixed model, exact and nearly perfect fits, changes in
exposure and an example where the initial trial exceeds the score limit.

## Stopping and limits

Each count is a `u64`. Exposures must be positive and finite, even on
zero-weight rows. Such rows are checked and then skipped. At least one
weight must be positive. All-zero counts are supported. With only an
unpenalized intercept and all-zero counts, the likelihood improves as
the intercept tends to negative infinity. Check `optimizer.stop` and
remember that meeting a gradient tolerance does not establish a finite
optimum.

The shared [fitting engine](../../crates/numkit/src/fitting/glm.rs)
uses the same [shape, arithmetic and L-BFGS limits](logistic.md#stopping-and-limits)
as logistic regression. Those limits also apply to the exposure. The
score bound of 32,768 applies before adding the offset. A model range
error during a trial allows the search to backtrack. The report always
uses the last accepted point and recomputes its diagnostics in one extra
evaluation. The deviance, penalty and combined objective are rounded
separately. Preparation stores one offset and count for each active row
with a positive count and takes at most one logarithm per such row.
