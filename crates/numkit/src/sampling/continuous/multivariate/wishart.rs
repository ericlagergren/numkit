//! Bartlett decomposition in the coordinates of a supplied scale factor.

use alloc::{vec, vec::Vec};

use super::{
    super::shapes::check_shape, Context, ConversionError, Decimal, Pcg32, check_lower, context,
    input,
};
use crate::DecimalDot;

/// Extra precision for the scalar draws before triangular projection.
const GUARD: usize = 24;

/// The row count was checked before entry. Compute all gamma shapes
/// before drawing any variates. Subtract the integral row index exactly
/// even when the last positive difference is far below one.
fn shapes(d: usize, df: &Decimal) -> Result<Vec<Decimal>, ConversionError> {
    input(df, true)?;
    if *df <= Decimal::from((d - 1) as u32) {
        return Err(ConversionError::Invalid);
    }
    if *df > Decimal::from(1_000_000) {
        return Err(ConversionError::Range);
    }
    let mut exact = Context::UNLIMITED;
    let mut values = Vec::with_capacity(d);
    for i in 0..d {
        let remaining = exact.sub(df, &Decimal::from(i as u32));
        let shape = exact.div(&remaining, &Decimal::from(2)).trim();
        check_shape(&shape)?;
        values.push(shape);
    }
    Ok(values)
}

/// Bartlett factors are guarded approximations. Reject entries with
/// fewer than eight estimated spare digits after cancellation.
/// Ignore zeros even when encoded with extreme exponents.
fn project(
    row: &[Decimal],
    scores: &[Decimal],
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
    // The positive diagonal supplies at least one score. At most
    // 16 score errors can add, so allow two more places for their sum.
    let reserve = if terms == 1 { 8 } else { 10 };
    let value = dot.finish_round(out);
    Ok(
        (value.is_finite() && !value.is_zero() && top - value.adjusted() <= GUARD as i64 - reserve)
            .then_some(value),
    )
}

impl Pcg32 {
    /// Draw the lower Cholesky factor of a Wishart variate.
    ///
    /// For dimension d, supply L, the lower Cholesky factor of the
    /// **scale** matrix V = L Lᵀ. Use full d×d row-major storage,
    /// with a positive diagonal and zero entries above it. The result
    /// B has the same layout. It represents X = B Bᵀ, positive definite
    /// in exact arithmetic. The target law has mean df V.
    ///
    /// Bartlett's construction uses B = L A. Visit the lower triangle
    /// of A by row, including the diagonal. Row i (starting at zero)
    /// draws i standard [normal](Self::normal) variates followed by
    /// the square root of a [gamma](Self::gamma) variate with shape
    /// (df−i)/2 and scale 2. Each scalar draw uses the midpoint grid
    /// with 24 guard digits. Exact dot products of the guarded values
    /// round once per output entry to nearest even. Finite tails and
    /// cancellation checks make this an approximation.
    ///
    /// Success consumes d(d+1) raw words. An error consumes none.
    /// Storage is O(d²) and the triangular product takes O(d³) work.
    ///
    /// # Errors
    ///
    /// Zero dimension, invalid matrix shape or factor, and df ≤ d−1
    /// give [`ConversionError::Invalid`]. Nonfinite inputs give
    /// [`ConversionError::NonFinite`]. [`ConversionError::Range`] covers
    /// limits and unresolved projections. Use d ≤ 16, 1–72 output
    /// digits, df ≤ 10⁶ and gamma shapes ≥ 10⁻¹⁶. Inputs and derived
    /// shapes may have at most 128 digits and nonzero entries have
    /// absolute adjusted exponent at most 128. Any exponent is valid
    /// for a zero factor entry.
    ///
    /// ```
    /// use numkit::{Decimal as D, sampling::Pcg32};
    /// let mut g = Pcg32::new(42, 54)?;
    /// let mut replay = g.clone();
    /// let scale = [2, 0, -1, 3].map(D::from);
    /// let b = g.wishart_cholesky(2, &D::from(4), &scale, 16)?;
    /// assert!(b[0] > D::ZERO && b[3] > D::ZERO);
    /// assert_eq!(b[1], D::ZERO);
    /// replay.advance(6);
    /// assert_eq!(g, replay);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn wishart_cholesky(
        &mut self,
        d: usize,
        df: &Decimal,
        lower: &[Decimal],
        precision: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        if !(1..=72).contains(&precision) {
            return Err(ConversionError::Range);
        }
        check_lower(d, lower)?;
        let shapes = shapes(d, df)?;
        let mut trial = self.clone();
        let digits = precision + GUARD;
        let mut work = context(digits)?;
        let mut columns = vec![Decimal::ZERO; d * d];
        // Visit A in stream order, storing each column contiguously.
        for (i, shape) in shapes.iter().enumerate() {
            for (j, column) in columns.chunks_exact_mut(d).take(i + 1).enumerate() {
                *column.get_mut(i).ok_or(ConversionError::Range)? = if j < i {
                    trial.normal(&Decimal::ZERO, &Decimal::ONE, digits)?
                } else {
                    let chi2 = trial.gamma(shape, &Decimal::from(2), digits)?;
                    let root = work.sqrt(&chi2);
                    if !root.is_finite() || root <= Decimal::ZERO {
                        return Err(ConversionError::Range);
                    }
                    root
                };
            }
        }
        let mut out = context(precision)?;
        let mut result = vec![Decimal::ZERO; d * d];
        for (i, (row, dst)) in lower
            .chunks_exact(d)
            .zip(result.chunks_exact_mut(d))
            .enumerate()
        {
            for (j, (column, value)) in columns.chunks_exact(d).zip(dst).take(i + 1).enumerate() {
                // L[i,k] A[k,j] can contribute only at j ≤ k ≤ i.
                let factors = row.get(j..=i).ok_or(ConversionError::Range)?;
                let scores = column.get(j..=i).ok_or(ConversionError::Range)?;
                *value = project(factors, scores, &mut out)?.ok_or(ConversionError::Range)?;
            }
        }
        *self = trial;
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::{ConversionError, Decimal as D, shapes};

    #[test]
    fn last_shape_before_rounding() -> Result<(), Box<dyn std::error::Error>> {
        let df = "15.0000000000000002".parse::<D>()?;
        let v = shapes(16, &df)?;
        assert_eq!(v.first(), Some(&"7.5000000000000001".parse::<D>()?));
        assert_eq!((v.len(), v.last()), (16, Some(&D::new(1, 16))));
        let smaller = "15.000000000000000199999999999999".parse::<D>()?;
        assert_eq!(shapes(16, &smaller), Err(ConversionError::Range));
        assert_eq!(shapes(16, &D::from(15)), Err(ConversionError::Invalid));
        Ok(())
    }
}
