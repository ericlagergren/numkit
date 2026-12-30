//! Weighted Bernoulli logistic regression with explicit quadratic penalties.
//!
//! Each [`Observation`] records one binary outcome. Add an explicit
//! predictor of one and a zero penalty for an unpenalized intercept.
//! See [`fit`] for the objective, stopping rules and arithmetic limits.

pub use super::glm::{MAX_ADJUSTED, MAX_ROWS, MAX_SCORE};
use super::{
    finite,
    glm::{self, GUARD, context, input, score},
};
use crate::{Context, ConversionError, Decimal, lbfgs};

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
        let guarded = self
            .precision
            .checked_add(GUARD)
            .ok_or(ConversionError::Range)?;
        let mut work = context(guarded)?;
        let z = score(&mut work, predictors, &self.optimizer.point)?;
        let t = tail(&mut work, &z)?;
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
/// Likelihood calculations use 12 guard digits, so `options.precision`
/// must lie within `1..=Context::MAX_PRECISION - 12`. The historical
/// [`MAX_ROWS`], [`MAX_ADJUSTED`] and [`MAX_SCORE`] constants remain
/// available for source compatibility. A final evaluation to report
/// deviance and penalty is additional to the optimizer's evaluation
/// count. Both diagnostics round separately.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for negative weights or
/// penalties, no positive-weight row or zero columns. Nonfinite data
/// give [`ConversionError::NonFinite`]. Returns [`ConversionError::Range`]
/// if reserving space fails, precision is out of range or arithmetic
/// fails at the start. A later unsupported model evaluation rejects that
/// trial in the line search. Optimizer errors propagate.
pub fn fit<const N: usize>(
    rows: &[Observation<N>],
    start: [Decimal; N],
    penalties: &[Decimal; N],
    options: &lbfgs::Options,
) -> Result<Report<N>, ConversionError> {
    let r = glm::fit(rows, start, penalties, options)?;
    Ok(Report {
        optimizer: r.optimizer,
        deviance: r.deviance,
        penalty: r.penalty,
        active_rows: r.active_rows,
        precision: options.precision,
    })
}

/// Compute exp(−|η|) and guard against an unavailable tail.
fn tail(cx: &mut Context, z: &Decimal) -> Result<Decimal, ConversionError> {
    let t = finite(cx.exp(&-z.abs()))?;
    if t.is_zero() {
        return Err(ConversionError::Range);
    }
    Ok(t)
}

impl<const N: usize> glm::Family<N> for Observation<N> {
    type Prepared = ();
    fn design(&self) -> (&[Decimal; N], &Decimal) {
        (&self.predictors, &self.weight)
    }
    fn prepare(&self, _: &mut Context) -> Result<(), ConversionError> {
        Ok(())
    }

    // For a correctly classified row the absolute score derivative of half
    // the deviance is t/(1+t). On the opposite side it is 1/(1+t). Never
    // obtain the small derivative by subtracting a probability from one.
    fn terms(
        &self,
        work: &mut Context,
        z: &Decimal,
        _: &(),
    ) -> Result<(Decimal, Decimal), ConversionError> {
        let t = tail(work, z)?;
        let aligned = (z >= &Decimal::ZERO) == self.success;
        let mut loss = finite(work.ln_1p(&t))?;
        if !aligned {
            loss = finite(work.add(&loss, &z.abs()))?;
        }
        let denominator = finite(work.add(&Decimal::ONE, &t))?;
        let numerator = if aligned { t } else { Decimal::ONE };
        let magnitude = finite(work.div(&numerator, &denominator))?;
        Ok((loss, if self.success { -magnitude } else { magnitude }))
    }
}
