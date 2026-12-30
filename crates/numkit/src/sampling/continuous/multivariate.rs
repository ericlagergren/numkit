//! Correlated simulation from a caller-supplied triangular factor.

use alloc::vec::Vec;

use super::{
    Context, ConversionError, Decimal, Decision, Interval, Pcg32, context, input, mark_needed,
    next_score_precision, project_bounds, score_bounds, start_precision,
};
mod wishart;

/// Check the full factor before using its rows or reserving storage.
fn check_lower(d: usize, lower: &[Decimal]) -> Result<usize, ConversionError> {
    if d == 0 {
        return Err(ConversionError::Invalid);
    }
    let size = d.checked_mul(d).ok_or(ConversionError::Range)?;
    if lower.len() != size {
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
    Ok(size)
}

/// Reserve and fill a vector without aborting on huge requested sizes.
fn alloc_filled<T: Clone>(len: usize, value: T) -> Result<Vec<T>, ConversionError> {
    let mut out = Vec::new();
    out.try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    out.resize(len, value);
    Ok(out)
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
    /// The finite grid truncates the tails. Directed score enclosures and
    /// exact affine dot products refine working precision until every
    /// coordinate's nearest-even rounding is proven.
    /// Cost is at most d inverse evaluations and O(d²) products per pass.
    ///
    /// A successful vector consumes 2d raw words. Refinement reuses those
    /// words. An error consumes none.
    ///
    /// # Errors
    ///
    /// Empty input, a wrong matrix length or a nontriangular or
    /// nonpositive-diagonal factor gives [`ConversionError::Invalid`].
    /// Nonfinite entries give [`ConversionError::NonFinite`]. Zero
    /// precision, precision above [`crate::Context::MAX_PRECISION`],
    /// overflow, underflow to zero, or exhausted storage give
    /// [`ConversionError::Range`].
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
        check_lower(d, lower)?;
        for x in mean {
            input(x, false)?;
        }
        self.normal_rows(mean, lower, context(precision)?, Context::MAX_GAUSSIAN_SEED)
    }

    /// Commit the stream only after every row has a certificate.
    fn normal_rows(
        &mut self,
        mean: &[Decimal],
        lower: &[Decimal],
        out: Context,
        limit: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        if out.precision() > limit {
            return Err(ConversionError::Range);
        }
        let d = mean.len();
        let mut trial = self.clone();
        let mut words = Vec::new();
        words
            .try_reserve_exact(d)
            .map_err(|_| ConversionError::Range)?;
        let mut tags = Vec::new();
        tags.try_reserve_exact(d)
            .map_err(|_| ConversionError::Range)?;
        for _ in 0..d {
            let word = trial.next_u64();
            words.push(word);
            tags.push(Some(word));
        }

        let mut values: Vec<Option<Decimal>> = alloc_filled(d, None)?;
        let mut scores: Vec<Option<Interval<Decimal>>> = alloc_filled(d, None)?;
        let mut needed = alloc_filled(d, true)?;
        let mut resolved = 0usize;
        let mut work_p = start_precision(out.precision())?.min(limit);
        loop {
            for ((&word, slot), &refine) in words.iter().zip(&mut scores).zip(&needed) {
                if !refine {
                    continue;
                }
                match score_bounds(word, work_p) {
                    Ok(bounds) => *slot = Some(bounds),
                    Err(ConversionError::Inexact) => *slot = None,
                    Err(err) => return Err(err),
                }
            }
            needed.fill(false);
            for (i, ((location, row), slot)) in mean
                .iter()
                .zip(lower.chunks_exact(d))
                .zip(&mut values)
                .enumerate()
            {
                if slot.is_some() {
                    continue;
                }
                let factors = row.get(..=i).ok_or(ConversionError::Range)?;
                let active = scores.get(..=i).ok_or(ConversionError::Range)?;
                let row_tags = tags.get(..=i).ok_or(ConversionError::Range)?;
                match project_bounds(location, factors, active, row_tags, &out, false)? {
                    Decision::Exact(value) => {
                        *slot = Some(value);
                        resolved += 1;
                    }
                    Decision::OutOfRange => return Err(ConversionError::Range),
                    Decision::Ambiguous => {
                        let flags = needed.get_mut(..=i).ok_or(ConversionError::Range)?;
                        mark_needed(factors, row_tags, flags)?;
                    }
                }
            }
            if resolved == d {
                let mut output = Vec::new();
                output
                    .try_reserve_exact(d)
                    .map_err(|_| ConversionError::Range)?;
                for value in values {
                    output.push(value.ok_or(ConversionError::Range)?);
                }
                *self = trial;
                return Ok(output);
            }
            let Some(next) = next_score_precision(work_p, limit) else {
                return Err(ConversionError::Range);
            };
            work_p = next;
        }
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
        // The last step clamps to the supplied limit and still runs.
        let expected = g.clone().multivariate_normal(&mean, &lower, 16)?;
        assert_eq!(g.normal_rows(&mean, &lower, context(16)?, 90)?, expected);
        let mut replay = saved;
        replay.advance(4);
        assert_eq!(g, replay);
        Ok(())
    }
}
