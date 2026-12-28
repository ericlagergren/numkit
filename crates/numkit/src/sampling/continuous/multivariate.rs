//! Correlated simulation from a caller-supplied triangular factor.

use alloc::vec::Vec;

use super::{ConversionError, Decimal, NORMAL_GUARDS, Pcg32, context, input, score};
use crate::{Context, DecimalDot};
mod wishart;

/// Check the full factor before using its rows or reserving storage.
fn check_lower(d: usize, lower: &[Decimal]) -> Result<(), ConversionError> {
    if d > 16 {
        return Err(ConversionError::Range);
    }
    if d == 0 || lower.len() != d * d {
        return Err(ConversionError::Invalid);
    }
    for (i, row) in lower.chunks_exact(d).enumerate() {
        for (j, x) in row.iter().enumerate() {
            input(x, i == j)?;
            if j > i && !x.is_zero() {
                return Err(ConversionError::Invalid);
            }
        }
    }
    Ok(())
}

/// Sum the exact products of guarded scores and factor entries.
/// Ignore zeros even when encoded with extreme exponents.
fn project(
    location: &Decimal,
    row: &[Decimal],
    scores: &[Decimal],
    guard: usize,
    out: &mut Context,
) -> Result<Option<Decimal>, ConversionError> {
    let mut dot = DecimalDot::new();
    let mut top = i64::MIN;
    let mut terms = 0;
    for (factor, z) in row.iter().zip(scores) {
        if !factor.is_zero() {
            dot.add_product(factor, z)?;
            top = top.max(factor.adjusted() + z.adjusted() + 1);
            terms += 1;
        }
    }
    if !location.is_zero() {
        dot.add_product(location, &Decimal::ONE)?;
    }
    // The positive diagonal supplies at least one score. At most
    // 16 score errors can add, so allow two more places for their sum.
    let reserve = if terms == 1 { 8 } else { 10 };
    let value = dot.finish_round(out);
    Ok(
        (value.is_finite() && !value.is_zero() && top - value.adjusted() <= guard as i64 - reserve)
            .then_some(value),
    )
}

impl Pcg32 {
    /// Draw a multivariate normal vector from a supplied Cholesky factor.
    ///
    /// With d = `mean.len()`, pass a full row-major d×d matrix L in
    /// `lower`. Element (i,j) is at `i*d + j`. The diagonal must be
    /// positive and entries above it must be zero. The covariance
    /// of the target distribution is L Lᵀ.
    ///
    /// This computes μ + Lz for d standard scores z in coordinate order.
    /// Each score uses the discrete midpoint grid of [`Self::unit_open`].
    /// The finite grid truncates the tails. Each output rounds the exact
    /// affine sum of guarded scores to nearest even. Guarding against
    /// cancellation is heuristic and does not guarantee correct rounding.
    /// Cost is d inverse evaluations and O(d²) products per attempt.
    ///
    /// A successful vector consumes 2d raw words. Retries reuse those
    /// words. An error consumes none.
    ///
    /// # Errors
    ///
    /// Empty input, a wrong matrix length or a nontriangular or
    /// nonpositive-diagonal factor gives [`ConversionError::Invalid`].
    /// Nonfinite entries give [`ConversionError::NonFinite`]. Use 1–16
    /// coordinates and 1–96 significant output digits. Nonzero inputs
    /// have at most 128 digits and absolute adjusted exponent at most
    /// 128. A limit or unresolved projection after 24, 80 and 160
    /// guard digits gives [`ConversionError::Range`].
    ///
    /// ```
    /// use numkit::{Decimal as D, sampling::Pcg32};
    /// let mut g = Pcg32::new(42, 54)?;
    /// let mut replay = g.clone();
    /// // L = [[2,0],[-1,3]] gives covariance [[4,-2],[-2,10]].
    /// let lower = [2, 0, -1, 3].map(D::from);
    /// let values = g.multivariate_normal(&[D::ONE, D::ZERO], &lower, 24)?;
    /// assert_eq!(values.len(), 2);
    /// replay.advance(4);
    /// assert_eq!(g, replay);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn multivariate_normal(
        &mut self,
        mean: &[Decimal],
        lower: &[Decimal],
        precision: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        let d = mean.len();
        if !(1..=96).contains(&precision) {
            return Err(ConversionError::Range);
        }
        check_lower(d, lower)?;
        for x in mean {
            input(x, false)?;
        }

        let mut trial = self.clone();
        let words: Vec<_> = (0..d).map(|_| trial.next_u64()).collect();
        let mut out = context(precision)?;
        for guard in NORMAL_GUARDS {
            let mut work = context(precision + guard)?;
            let Some(scores) = words
                .iter()
                .map(|&w| score(w, &mut work))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let mut values = Vec::with_capacity(d);
            for (location, row) in mean.iter().zip(lower.chunks_exact(d)) {
                let Some(value) = project(location, row, &scores, guard, &mut out)? else {
                    break;
                };
                values.push(value);
            }
            if values.len() == d {
                *self = trial;
                return Ok(values);
            }
        }
        Err(ConversionError::Range)
    }
}
