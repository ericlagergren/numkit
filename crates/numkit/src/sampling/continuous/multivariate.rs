//! Correlated simulation from a caller-supplied triangular factor.

use alloc::vec::Vec;

use super::{ConversionError, Decimal, Pcg32, context, input, normal::Scores};
use crate::Context;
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
    /// grid transform to nearest, ties to even. Rows share verified score
    /// brackets. Only an ambiguous row needs further refinement.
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
    /// 128. Exceeding a limit or failing to certify any row within the
    /// Gaussian inverse seed limit gives [`ConversionError::Range`].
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

        self.normal_rows(mean, lower, context(precision)?, Context::MAX_GAUSSIAN_SEED)
    }

    /// All inputs are validated. Keep the stream private until every
    /// row has a certificate, including at the final permitted width.
    fn normal_rows(
        &mut self,
        mean: &[Decimal],
        lower: &[Decimal],
        mut out: Context,
        limit: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        let d = mean.len();
        let mut trial = self.clone();
        let words: Vec<_> = (0..d).map(|_| trial.next_u64()).collect();
        let mut scores = Scores::default();
        let mut values = Vec::with_capacity(d);
        for (location, row) in mean.iter().zip(lower.chunks_exact(d)) {
            let terms = words.iter().copied().zip(row);
            values.push(scores.project(location, terms, &mut out, limit)?);
        }
        *self = trial;
        Ok(values)
    }
}

#[cfg(test)]
mod tests {
    use super::{ConversionError, Decimal as D, Pcg32, context};

    #[test]
    fn exhausted_second_row_does_not_commit() -> Result<(), Box<dyn std::error::Error>> {
        let mut g = Pcg32::new(42, 54)?;
        let saved = g.clone();
        let mean = [
            D::ZERO,
            "0.046221960039621362936024374746449947904738676493006497".parse()?,
        ];
        let lower = [D::ONE, D::ZERO, D::ONE, D::new(1, 100)];
        // The first score resolves at 32 digits, but the second row
        // cancels over 50 digits. Exercise exhaustion at the clamped retry.
        assert!(
            g.clone()
                .normal_rows(&[D::ZERO], &[D::ONE], context(16)?, 32)
                .is_ok()
        );
        assert_eq!(
            g.normal_rows(&mean, &lower, context(16)?, 64),
            Err(ConversionError::Range)
        );
        assert_eq!(g, saved);
        // The last step clamps 112 to the supplied limit and still runs.
        let expected = g.clone().multivariate_normal(&mean, &lower, 16)?;
        assert_eq!(g.normal_rows(&mean, &lower, context(16)?, 90)?, expected);
        let mut replay = saved;
        replay.advance(4);
        assert_eq!(g, replay);
        Ok(())
    }
}
