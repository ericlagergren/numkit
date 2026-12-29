//! Weighted Poisson regression with a log link and exposure offsets.
//!
//! Use [`fit`] for nonnegative integer counts observed over different
//! amounts of time, distance or other positive exposure.

pub use super::glm::{MAX_ADJUSTED, MAX_ROWS, MAX_SCORE};
use super::{
    finite,
    glm::{self, GUARD, context, input, score},
};
use crate::{Context, ConversionError, Decimal, lbfgs};

/// One observed event count over a positive exposure.
#[derive(Clone, Debug, PartialEq)]
pub struct Observation<const N: usize> {
    /// Design columns, including an explicit intercept if desired.
    pub predictors: [Decimal; N],
    /// Observed number of events.
    pub count: u64,
    /// Positive multiplier of the fitted event rate.
    pub exposure: Decimal,
    /// Nonnegative multiplier of this row's deviance. Zero omits the row.
    pub weight: Decimal,
}

/// Last accepted log-rate model and diagnostics.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Coefficients in `point`, total objective in `value`, gradient,
    /// work counts and stopping reason.
    pub optimizer: lbfgs::Report<N>,
    /// Weighted Poisson deviance without the quadratic penalty.
    pub deviance: Decimal,
    /// Sum of per-column penalties times squared coefficients.
    pub penalty: Decimal,
    /// Number of positive-weight rows.
    pub active_rows: usize,
    /// Significant digits used for predictions.
    precision: usize,
}

impl<const N: usize> Report<N> {
    /// Compute the expected count exposure × exp(xᵀβ). Use unit exposure
    /// to predict the rate.
    ///
    /// # Errors
    ///
    /// Invalid predictors, exposures or arithmetic limits produce the
    /// same errors as [`fit`].
    pub fn mean(
        &self,
        predictors: &[Decimal; N],
        exposure: &Decimal,
    ) -> Result<Decimal, ConversionError> {
        check_exposure(exposure)?;
        predictors.iter().try_for_each(input)?;
        self.optimizer.point.iter().try_for_each(input)?;
        let mut work = context(self.precision + GUARD)?;
        let z = score(&mut work, predictors, &self.optimizer.point)?;
        let expected = mean(&mut work, &z, exposure)?;
        finite(context(self.precision)?.round(&expected))
    }
}

/// Fit a Poisson model by minimizing the weighted deviance plus
/// Σⱼ λⱼ βⱼ² with [`lbfgs::Options::minimize`].
///
/// For count y and mean μ = exposure × exp(xᵀβ) each row contributes
/// 2w(μ − y + y ln(y/μ)). For a zero count use 2wμ. Weights are not
/// normalized. Include a column of ones and a zero penalty there to
/// fit an unpenalized intercept.
///
/// Inspect `optimizer.stop` before using the fit. A small gradient
/// alone cannot establish existence or uniqueness. For example, all
/// zero counts with just an unpenalized intercept have no finite
/// optimum. Near cancellation of a score against ln(exposure/y) can
/// cost relative precision. No accuracy or convergence is guaranteed.
///
/// ```
/// use numkit::{Decimal as D, fitting::poisson::{Observation, fit}, lbfgs};
/// let rows = [Observation {
///     predictors: [D::ONE], count: 3, exposure: D::from(3), weight: D::ONE,
/// }];
/// let model = fit(&rows, [D::ZERO], &[D::ZERO], &lbfgs::Options::default())?;
/// assert_eq!(model.optimizer.stop, lbfgs::Stop::Zero);
/// assert_eq!(model.deviance, D::ZERO);
/// assert_eq!(model.mean(&[D::ONE], &D::from(7))?, D::from(7));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// Use 1–64 columns. Predictors, weights, penalties, exposures
/// and coefficients have at most 4,096 digits and absolute adjusted
/// exponent at most [`MAX_ADJUSTED`].
/// The score xᵀβ must have magnitude at most [`MAX_SCORE`], before
/// the exposure offset. Likelihood calculations use 12 guard digits.
/// One evaluation beyond the optimizer's count supplies the separately
/// rounded deviance and penalty.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for nonpositive exposures,
/// negative weights or penalties, no active rows or zero columns.
/// Nonfinite data give [`ConversionError::NonFinite`]. Returns
/// [`ConversionError::Range`] if reserving space for active rows fails
/// or if a size or arithmetic limit is exceeded at the start, including
/// a reduction spanning over 65,536 places. Later model range errors
/// reject the trial. Optimizer errors propagate.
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

/// Reject a nonpositive observation window even on an omitted row.
fn check_exposure(exposure: &Decimal) -> Result<(), ConversionError> {
    input(exposure)?;
    if exposure <= &Decimal::ZERO {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Multiply the positive rate by the caller's exposure.
fn mean(cx: &mut Context, z: &Decimal, exposure: &Decimal) -> Result<Decimal, ConversionError> {
    let rate = finite(cx.exp(z))?;
    let expected = finite(cx.mul(exposure, &rate))?;
    if expected.is_zero() {
        return Err(ConversionError::Range);
    }
    Ok(expected)
}

/// Return exp(r)−1−r and exp(r)−1. For |r|≤1/4 start at the quadratic
/// term to avoid cancellation. Each next term has magnitude at most
/// 1/12 of the previous one, so p+3 more terms give a truncation error
/// below 10^(−p) times the quadratic term. Arithmetic still rounds.
fn exponential_terms(cx: &mut Context, r: &Decimal) -> Result<(Decimal, Decimal), ConversionError> {
    if r.is_zero() {
        return Ok((Decimal::ZERO, Decimal::ZERO));
    }
    if r.abs() > Decimal::new(25, 2) {
        let derivative = finite(cx.exp_m1(r))?;
        return Ok((finite(cx.sub(&derivative, r))?, derivative));
    }
    let square = finite(cx.mul(r, r))?;
    let mut term = finite(cx.div(&square, &Decimal::from(2)))?;
    let mut loss = term.clone();
    for n in 3..=cx.precision() + 5 {
        let product = finite(cx.mul(&term, r))?;
        term = finite(cx.div(&product, &Decimal::from(n)))?;
        let next = finite(cx.add(&loss, &term))?;
        if next == loss {
            break;
        }
        loss = next;
    }
    let derivative = finite(cx.add(&loss, r))?;
    Ok((loss, derivative))
}

impl<const N: usize> glm::Family<N> for Observation<N> {
    // Store (y, ln(exposure/y)) for positive counts only.
    type Prepared = Option<(Decimal, Decimal)>;

    fn design(&self) -> (&[Decimal; N], &Decimal) {
        (&self.predictors, &self.weight)
    }

    fn prepare(&self, cx: &mut Context) -> Result<Self::Prepared, ConversionError> {
        check_exposure(&self.exposure)?;
        if self.count == 0 || self.weight.is_zero() {
            return Ok(None);
        }
        let count = Decimal::from(self.count);
        // Preserve a small displacement even if exposure / count
        // rounds to one. Use a direct logarithm near a zero ratio.
        let difference = finite(cx.sub(&self.exposure, &count))?;
        let half = finite(cx.div(&count, &Decimal::from(2)))?;
        let offset = if difference.abs() <= half {
            let delta = finite(cx.div(&difference, &count))?;
            finite(cx.ln_1p(&delta))?
        } else {
            let ratio = finite(cx.div(&self.exposure, &count))?;
            finite(cx.ln(&ratio))?
        };
        Ok(Some((count, offset)))
    }

    fn terms(
        &self,
        cx: &mut Context,
        z: &Decimal,
        prepared: &Self::Prepared,
    ) -> Result<(Decimal, Decimal), ConversionError> {
        let Some((count, offset)) = prepared else {
            let expected = mean(cx, z, &self.exposure)?;
            return Ok((expected.clone(), expected));
        };
        let r = finite(cx.add(z, offset))?;
        let (loss, derivative) = exponential_terms(cx, &r)?;
        Ok((
            finite(cx.mul(count, &loss))?,
            finite(cx.mul(count, &derivative))?,
        ))
    }
}
