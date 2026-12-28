//! Weighted Bernoulli logistic regression with explicit quadratic penalties.
//!
//! Each [`Observation`] records one binary outcome. Add an explicit
//! predictor of one and a zero penalty for an unpenalized intercept.
//! See [`fit`] for the objective, stopping rules and arithmetic limits.

use super::{accumulator, dot, finite, validate};
use crate::{Context, ConversionError, Decimal, lbfgs};

/// Maximum number of observations, including zero-weight rows.
pub const MAX_ROWS: usize = 4096;
/// Maximum absolute adjusted exponent of each numerical input or coefficient.
pub const MAX_ADJUSTED: u64 = 8192;
/// Maximum absolute linear predictor at guarded working precision.
pub const MAX_SCORE: i32 = 32768;

/// A row of predictors with a binary response and a nonnegative weight.
#[derive(Clone, Debug, PartialEq)]
pub struct Observation<const N: usize> {
    /// All design columns, including any intercept.
    pub predictors: [Decimal; N],
    /// True for a success, false for a failure.
    pub success: bool,
    /// Contribution to the likelihood. Zero excludes this row from the fit.
    pub weight: Decimal,
}

/// Last accepted logistic model and diagnostics.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Coefficients in `point`, total objective in `value`, gradient,
    /// work counts and the optimizer's stopping reason.
    pub optimizer: lbfgs::Report<N>,
    /// Weighted Bernoulli deviance, excluding all penalties.
    pub deviance: Decimal,
    /// Sum of the per-column penalties times the squared coefficients.
    pub penalty: Decimal,
    /// Count of positive-weight rows.
    pub active_rows: usize,
    /// Significant digits used for the returned probabilities.
    precision: usize,
}

impl<const N: usize> Report<N> {
    /// Compute (probability of failure, probability of success) using the
    /// reported coefficients. Evaluate each tail directly so a small
    /// probability can survive when the larger one rounds to one.
    /// The separately rounded results need not sum exactly to one.
    ///
    /// # Errors
    ///
    /// Invalid predictors or arithmetic limits produce the same errors
    /// as [`fit`].
    pub fn probabilities(
        &self,
        predictors: &[Decimal; N],
    ) -> Result<(Decimal, Decimal), ConversionError> {
        predictors.iter().try_for_each(input)?;
        self.optimizer.point.iter().try_for_each(input)?;
        let mut cx = context(self.precision)?;
        let mut work = context(self.precision + 12)?;
        let (z, t) = score(&mut work, predictors, &self.optimizer.point)?;
        let denominator = finite(work.add(&Decimal::ONE, &t))?;
        let small = finite(cx.div(&t, &denominator))?;
        let large = finite(cx.div(&Decimal::ONE, &denominator))?;
        Ok(if z < Decimal::ZERO {
            (large, small)
        } else {
            (small, large)
        })
    }
}

/// Fit a binary logistic model by minimizing weighted Bernoulli deviance
/// plus a diagonal quadratic penalty, using [`lbfgs::Options::minimize`].
///
/// For linear predictor η = xᵀβ, let s be +1 for success and −1 for
/// failure. Minimize 2 Σᵢ wᵢ ln(1 + exp(−sᵢ ηᵢ)) + Σⱼ λⱼ βⱼ².
/// Inputs are used without normalization or an implicit intercept.
/// Use the returned optimizer's `stop` to distinguish a small gradient
/// from a work limit or failed search. Separation can produce arbitrarily
/// small gradients without a finite unpenalized optimum. This method
/// provides no certificate of existence, uniqueness or convergence.
///
/// ```
/// use numkit::{Decimal as D, fitting::logistic::{fit,Observation},lbfgs};
/// let rows = [true,false].map(|success| Observation {
///     predictors: [D::ONE], success, weight: D::ONE,
/// });
/// let model = fit(&rows, [D::ZERO], &[D::ZERO], &lbfgs::Options::default())?;
/// assert_eq!(model.optimizer.stop, lbfgs::Stop::Zero);
/// let (failure,success) = model.probabilities(&[D::ONE])?;
/// assert_eq!(success,D::new(5,1));
/// assert_eq!(failure,success);
/// # Ok::<(),numkit::ConversionError>(())
/// ```
///
/// Supports 1 to 64 columns and at most [`MAX_ROWS`] observations. Each
/// predictor, weight, penalty and coefficient is limited to 4,096 digits
/// and [`MAX_ADJUSTED`] in absolute adjusted exponent. Scores must
/// not exceed [`MAX_SCORE`] in magnitude. Likelihood calculations use
/// 12 guard digits. A final evaluation to report deviance and penalty
/// is additional to the optimizer's evaluation count. Both diagnostics
/// round separately.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for negative weights or
/// penalties, no positive-weight row or zero columns. Nonfinite data
/// give [`ConversionError::NonFinite`]. Size limits, arithmetic failures
/// at the start or an inner product spanning over 65,536 places give
/// [`ConversionError::Range`]. A later unsupported model evaluation
/// rejects that trial in the line search. Optimizer errors propagate.
pub fn fit<const N: usize>(
    rows: &[Observation<N>],
    start: [Decimal; N],
    penalties: &[Decimal; N],
    options: &lbfgs::Options,
) -> Result<Report<N>, ConversionError> {
    if rows.len() > MAX_ROWS || N > 64 {
        return Err(ConversionError::Range);
    }
    let mut active_rows = 0;
    for row in rows {
        row.predictors.iter().try_for_each(input)?;
        nonnegative(&row.weight)?;
        if !row.weight.is_zero() {
            active_rows += 1;
        }
    }
    if active_rows == 0 || N == 0 {
        return Err(ConversionError::Invalid);
    }
    penalties.iter().try_for_each(nonnegative)?;
    let mut first = true;
    let optimizer = options.minimize(start, |cx, point| {
        let initial = core::mem::take(&mut first);
        match evaluate(cx, rows, point, penalties) {
            Ok(m) => Ok((m.value, m.gradient)),
            Err(ConversionError::Range) if !initial => {
                Ok((Decimal::INFINITY, [const { Decimal::ZERO }; N]))
            }
            Err(e) => Err(e),
        }
    })?;
    let mut cx = context(options.precision)?;
    let metrics = evaluate(&mut cx, rows, &optimizer.point, penalties)?;
    Ok(Report {
        optimizer,
        deviance: metrics.deviance,
        penalty: metrics.penalty,
        active_rows,
        precision: options.precision,
    })
}

/// Objective and first derivatives from one set of linear predictors.
struct Metrics<const N: usize> {
    /// Deviance plus penalty at optimizer precision.
    value: Decimal,
    /// Derivative of the total objective in each coordinate.
    gradient: [Decimal; N],
    /// Data contribution to the objective.
    deviance: Decimal,
    /// Regularization contribution.
    penalty: Decimal,
}

/// Keep exponent spans and the size of the arithmetic bounded.
fn input(x: &Decimal) -> Result<(), ConversionError> {
    validate(x)?;
    if x.adjusted().unsigned_abs() > MAX_ADJUSTED {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Weights and penalties must be nonnegative and finite.
fn nonnegative(x: &Decimal) -> Result<(), ConversionError> {
    input(x)?;
    if x < &Decimal::ZERO {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Use an isolated nearest-even context for model computations.
fn context(precision: usize) -> Result<Context, ConversionError> {
    Context::new(precision).map_err(|_| ConversionError::Range)
}

/// Return η and exp(−|η|), with a direct guard against an unavailable tail.
fn score<const N: usize>(
    cx: &mut Context,
    x: &[Decimal; N],
    point: &[Decimal; N],
) -> Result<(Decimal, Decimal), ConversionError> {
    let z = dot(cx, x.iter().zip(point))?;
    let a = z.abs();
    if a > Decimal::from(MAX_SCORE) {
        return Err(ConversionError::Range);
    }
    let t = finite(cx.exp(&-a))?;
    if t.is_zero() {
        return Err(ConversionError::Range);
    }
    Ok((z, t))
}

/// Evaluate the loss, its derivative in each column and both diagnostics.
/// For a correctly classified row the absolute score derivative of half
/// the deviance is t/(1+t). On the opposite side it is 1/(1+t). Never
/// obtain the small derivative by subtracting a probability from one.
fn evaluate<const N: usize>(
    cx: &mut Context,
    rows: &[Observation<N>],
    point: &[Decimal; N],
    penalties: &[Decimal; N],
) -> Result<Metrics<N>, ConversionError> {
    point.iter().try_for_each(input)?;
    let mut work = context(cx.precision() + 12)?;
    let mut data = accumulator()?;
    let mut regularizer = accumulator()?;
    let mut slopes: [_; N] = core::array::from_fn(|_| data.clone());
    for row in rows {
        if row.weight.is_zero() {
            continue;
        }
        let (z, t) = score(&mut work, &row.predictors, point)?;
        let aligned = (z >= Decimal::ZERO) == row.success;
        let mut loss = finite(work.ln_1p(&t))?;
        if !aligned {
            loss = finite(work.add(&loss, &z.abs()))?;
        }
        data.add_product(&row.weight, &loss)?;

        let denominator = finite(work.add(&Decimal::ONE, &t))?;
        let numerator = if aligned { t } else { Decimal::ONE };
        let magnitude = finite(work.div(&numerator, &denominator))?;
        let factor = finite(work.mul(&row.weight, &magnitude))?;
        let signed = if row.success { -factor } else { factor };
        for (slope, x) in slopes.iter_mut().zip(&row.predictors) {
            slope.add_product(&signed, x)?;
        }
    }
    let mut gradient = [const { Decimal::ZERO }; N];
    for (((b, lambda), slope), g) in point
        .iter()
        .zip(penalties)
        .zip(&mut slopes)
        .zip(&mut gradient)
    {
        if !lambda.is_zero() {
            let term = finite(work.mul(lambda, b))?;
            regularizer.add_product(&term, b)?;
            slope.add_product(lambda, b)?;
        }
        let half = finite(slope.finish_round(&mut work))?;
        *g = finite(cx.add(&half, &half))?;
    }
    let half = finite(data.finish_round(&mut work))?;
    let deviance = finite(work.add(&half, &half))?;
    let penalty = finite(regularizer.finish_round(&mut work))?;
    Ok(Metrics {
        value: finite(cx.add(&deviance, &penalty))?,
        gradient,
        deviance: finite(cx.round(&deviance))?,
        penalty: finite(cx.round(&penalty))?,
    })
}
