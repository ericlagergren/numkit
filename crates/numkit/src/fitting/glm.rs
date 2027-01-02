//! Checked weighted reductions and common L-BFGS policy for GLMs.

use alloc::vec::Vec;

use super::{accumulator, dot, finite, try_vec, validate, vec_to_array};
use crate::{Context, ConversionError, Decimal, lbfgs};

/// Former observation limit, retained for source compatibility.
/// Both fitting functions accept longer slices.
pub const MAX_ROWS: usize = 4096;
/// Former adjusted-exponent limit, retained for source compatibility.
/// Both fitting functions accept larger and smaller finite exponents.
pub const MAX_ADJUSTED: u64 = 8192;
/// Former linear-predictor magnitude limit, retained for source compatibility.
/// Both fitting functions evaluate scores until the underlying arithmetic fails.
pub const MAX_SCORE: i32 = 32768;

/// Additional significant digits for the likelihood and model diagnostics.
pub(super) const GUARD: usize = 12;

/// Model-specific preparation and derivatives for a single observation.
pub(super) trait Family<const N: usize> {
    /// Cached information that stays constant during the fit.
    type Prepared;
    /// Design columns and observation weight.
    fn design(&self) -> (&[Decimal; N], &Decimal);
    /// Validate response-specific data, even on zero-weight rows.
    fn prepare(&self, cx: &mut Context) -> Result<Self::Prepared, ConversionError>;
    /// Half the unweighted deviance and its derivative with respect to η.
    fn terms(
        &self,
        cx: &mut Context,
        score: &Decimal,
        prepared: &Self::Prepared,
    ) -> Result<(Decimal, Decimal), ConversionError>;
}

/// Common diagnostics from the last accepted iterate.
pub(super) struct Fit<const N: usize> {
    /// L-BFGS result.
    pub(super) optimizer: lbfgs::Report<N>,
    /// Weighted deviance at that point.
    pub(super) deviance: Decimal,
    /// Penalty at that point.
    pub(super) penalty: Decimal,
    /// Count of observations with positive weight.
    pub(super) active_rows: usize,
}

/// Reject unsupported initial scores and let the search backtrack on
/// out-of-range trial scores. Re-evaluate the retained point to separate
/// the likelihood and penalty, even after a rejected final trial.
pub(super) fn fit<const N: usize, R: Family<N>>(
    rows: &[R],
    start: [Decimal; N],
    penalties: &[Decimal; N],
    options: &lbfgs::Options,
) -> Result<Fit<N>, ConversionError> {
    if options.precision == 0 || options.precision > Context::MAX_PRECISION.saturating_sub(GUARD) {
        return Err(ConversionError::Range);
    }
    let mut work = context(options.precision + GUARD)?;
    let mut prepared = Vec::new();
    for row in rows {
        let (predictors, weight) = row.design();
        predictors.iter().try_for_each(input)?;
        nonnegative(weight)?;
        let state = row.prepare(&mut work)?;
        if !weight.is_zero() {
            prepared
                .try_reserve(1)
                .map_err(|_| ConversionError::Range)?;
            prepared.push((row, state));
        }
    }
    if prepared.is_empty() || N == 0 {
        return Err(ConversionError::Invalid);
    }
    penalties.iter().try_for_each(nonnegative)?;
    let mut first = true;
    let optimizer = options.minimize(start, |cx, point| {
        let initial = core::mem::take(&mut first);
        match evaluate(cx, &prepared, point, penalties) {
            Ok(m) => Ok((m.value, m.gradient)),
            Err(ConversionError::Range) if !initial => {
                Ok((Decimal::INFINITY, [const { Decimal::ZERO }; N]))
            }
            Err(e) => Err(e),
        }
    })?;
    let mut cx = context(options.precision)?;
    let metrics = evaluate(&mut cx, &prepared, &optimizer.point, penalties)?;
    Ok(Fit {
        optimizer,
        deviance: metrics.deviance,
        penalty: metrics.penalty,
        active_rows: prepared.len(),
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

/// Reject nonfinite numerical inputs and coefficients.
pub(super) const fn input(x: &Decimal) -> Result<(), ConversionError> {
    validate(x)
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
pub(super) fn context(precision: usize) -> Result<Context, ConversionError> {
    if !crate::coeff::fits((precision as u64).saturating_add(2052)) {
        return Err(ConversionError::Range);
    }
    Context::new(precision).map_err(|_| ConversionError::Range)
}

/// Evaluate the linear predictor with one rounding.
pub(super) fn score<const N: usize>(
    cx: &mut Context,
    x: &[Decimal; N],
    point: &[Decimal; N],
) -> Result<Decimal, ConversionError> {
    dot(cx, x.iter().zip(point))
}

/// Use a separate exact dot product per column. Round the combined loss
/// and penalty in the optimizer context, with separate diagnostic fields.
fn evaluate<const N: usize, R: Family<N>>(
    cx: &mut Context,
    rows: &[(&R, R::Prepared)],
    point: &[Decimal; N],
    penalties: &[Decimal; N],
) -> Result<Metrics<N>, ConversionError> {
    point.iter().try_for_each(input)?;
    let guarded = cx
        .precision()
        .checked_add(GUARD)
        .ok_or(ConversionError::Range)?;
    let mut work = context(guarded)?;
    let mut data = accumulator();
    let mut regularizer = accumulator();
    let mut slopes = Vec::new();
    slopes
        .try_reserve_exact(N)
        .map_err(|_| ConversionError::Range)?;
    slopes.resize_with(N, accumulator);
    for (row, prepared) in rows {
        let (predictors, weight) = row.design();
        let z = score(&mut work, predictors, point)?;
        let (loss, derivative) = row.terms(&mut work, &z, prepared)?;
        data.add_product(weight, &loss)?;
        let signed = finite(work.mul(weight, &derivative))?;
        for (slope, x) in slopes.iter_mut().zip(predictors) {
            slope.add_product(&signed, x)?;
        }
    }
    let mut gradient = try_vec(Decimal::ZERO, N)?;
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
        gradient: vec_to_array(gradient)?,
        deviance: finite(cx.round(&deviance))?,
        penalty: finite(cx.round(&penalty))?,
    })
}
