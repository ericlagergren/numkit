//! Bartlett decomposition in the coordinates of a supplied scale factor.

use alloc::vec::Vec;

use super::{
    super::{
        Context, ConversionError, Decimal, Decision, Interval, Pcg32, Rounding, Status, context,
        directed, input, mark_needed, midpoint, next_precision, project_bounds, score_bounds,
        start_precision,
    },
    alloc_filled, check_lower,
};

/// The row count was checked before entry. Compute all gamma shapes
/// before drawing any variates. Subtract the integral row index exactly
/// even when the last positive difference is far below one.
fn shapes(d: usize, df: &Decimal) -> Result<Vec<Decimal>, ConversionError> {
    input(df, true)?;
    if *df <= Decimal::from(d - 1) {
        return Err(ConversionError::Invalid);
    }
    let mut exact = Context::UNLIMITED;
    let two = Decimal::from(2);
    let mut values = Vec::new();
    values
        .try_reserve_exact(d)
        .map_err(|_| ConversionError::Range)?;
    for i in 0..d {
        exact.clear_status();
        let remaining = exact.sub(df, &Decimal::from(i));
        let shape = exact.div(&remaining, &two);
        if !remaining.is_finite()
            || !shape.is_finite()
            || exact.status().contains(Status::INSUFFICIENT_STORAGE)
            || shape <= Decimal::ZERO
        {
            return Err(ConversionError::Range);
        }
        values.push(shape.trim());
    }
    Ok(values)
}

/// Enclose the square root of a Gamma(shape, 2) midpoint quantile.
fn chi_bounds(
    word: u64,
    shape: &Decimal,
    work: &mut Context,
) -> Result<Interval<Decimal>, ConversionError> {
    let p = midpoint(word.min(!word));
    let upper = word > !word;
    let two = Decimal::from(2);
    let lo = directed(work, Rounding::Floor, |c| {
        if upper {
            c.gamma_isf(&p, shape, &two)
        } else {
            c.gamma_inv(&p, shape, &two)
        }
    })?;
    let hi = directed(work, Rounding::Ceiling, |c| {
        if upper {
            c.gamma_isf(&p, shape, &two)
        } else {
            c.gamma_inv(&p, shape, &two)
        }
    })?;
    if lo <= Decimal::ZERO {
        return Err(ConversionError::Range);
    }
    let root = Interval::new(lo, hi)?.sqrt_with(work)?;
    if root.as_bounds().0 <= &Decimal::ZERO {
        return Err(ConversionError::Range);
    }
    Ok(root)
}

/// Number of lower-triangular entries d(d+1)/2 for a positive checked dimension.
fn triangular_count(d: usize) -> Result<usize, ConversionError> {
    let next = d.checked_add(1).ok_or(ConversionError::Range)?;
    if d.is_multiple_of(2) {
        (d / 2).checked_mul(next)
    } else {
        d.checked_mul(next / 2)
    }
    .ok_or(ConversionError::Range)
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
    /// (df−i)/2 and scale 2. Directed enclosures of A and exact triangular
    /// dot products refine working precision until every entry's
    /// nearest-even rounding is proven.
    ///
    /// Success consumes d(d+1) raw words. Refinement reuses those words.
    /// An error consumes none. Storage is O(d²) and the triangular product
    /// takes O(d³) work per pass.
    ///
    /// # Errors
    ///
    /// Zero dimension, invalid matrix shape or factor, and df ≤ d−1
    /// give [`ConversionError::Invalid`]. Nonfinite inputs give
    /// [`ConversionError::NonFinite`]. [`ConversionError::Range`] covers
    /// zero precision, precision above [`Context::MAX_PRECISION`],
    /// overflow, underflow to zero, unresolved inverses, or exhausted
    /// storage. Any exponent is valid for a zero factor entry.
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
        let size = check_lower(d, lower)?;
        let shapes = shapes(d, df)?;
        let out = context(precision)?;
        let tri = triangular_count(d)?;

        let mut trial = self.clone();
        let mut words = Vec::new();
        words
            .try_reserve_exact(tri)
            .map_err(|_| ConversionError::Range)?;
        // Column-major normal word tags: Some(word) for j < i, None for the diagonal chi entry.
        let mut word_columns: Vec<Option<u64>> = alloc_filled(size, None)?;
        for i in 0..d {
            for (j, col) in word_columns.chunks_exact_mut(d).take(i + 1).enumerate() {
                let word = trial.next_u64();
                words.push(word);
                if j < i
                    && let Some(slot) = col.get_mut(i)
                {
                    *slot = Some(word);
                }
            }
        }

        // Store A and its refinement flags column-major so column slices
        // j..=i are contiguous when forming B[i,j] = sum_{k=j..=i} L[i,k] A[k,j].
        let mut columns: Vec<Option<Interval<Decimal>>> = alloc_filled(size, None)?;
        let mut needed = alloc_filled(size, false)?;
        for i in 0..d {
            for col in needed.chunks_exact_mut(d).take(i + 1) {
                if let Some(flag) = col.get_mut(i) {
                    *flag = true;
                }
            }
        }
        let mut result: Vec<Option<Decimal>> = alloc_filled(size, Some(Decimal::ZERO))?;
        for (i, row) in result.chunks_exact_mut(d).enumerate() {
            for slot in row.iter_mut().take(i + 1) {
                *slot = None;
            }
        }

        let mut resolved = 0usize;
        let mut work_p = start_precision(precision)?;
        loop {
            let mut work = context(work_p)?;
            let mut word_iter = words.iter().copied();
            for (i, shape) in shapes.iter().enumerate() {
                for (j, (column, flags)) in columns
                    .chunks_exact_mut(d)
                    .zip(needed.chunks_exact(d))
                    .take(i + 1)
                    .enumerate()
                {
                    let word = word_iter.next().ok_or(ConversionError::Range)?;
                    if !flags.get(i).copied().unwrap_or(false) {
                        continue;
                    }
                    let slot = column.get_mut(i).ok_or(ConversionError::Range)?;
                    let entry = if j < i {
                        score_bounds(word, &mut work)
                    } else {
                        chi_bounds(word, shape, &mut work)
                    };
                    match entry {
                        Ok(bounds) => *slot = Some(bounds),
                        Err(ConversionError::Inexact) => *slot = None,
                        Err(err) => return Err(err),
                    }
                }
            }

            needed.fill(false);
            for (i, (row, dst)) in lower
                .chunks_exact(d)
                .zip(result.chunks_exact_mut(d))
                .enumerate()
            {
                for (j, (((column, word_col), flags), slot)) in columns
                    .chunks_exact(d)
                    .zip(word_columns.chunks_exact(d))
                    .zip(needed.chunks_exact_mut(d))
                    .zip(dst)
                    .take(i + 1)
                    .enumerate()
                {
                    if slot.is_some() {
                        continue;
                    }
                    // L[i,k] A[k,j] can contribute only at j ≤ k ≤ i.
                    let factors = row.get(j..=i).ok_or(ConversionError::Range)?;
                    let scores = column.get(j..=i).ok_or(ConversionError::Range)?;
                    let col_tags = word_col.get(j..=i).ok_or(ConversionError::Range)?;
                    match project_bounds(&Decimal::ZERO, factors, scores, col_tags, &out, i == j)? {
                        Decision::Exact(value) => {
                            *slot = Some(value);
                            resolved += 1;
                        }
                        Decision::OutOfRange => return Err(ConversionError::Range),
                        Decision::Ambiguous => {
                            let col_flags = flags.get_mut(j..=i).ok_or(ConversionError::Range)?;
                            mark_needed(factors, col_tags, col_flags)?;
                        }
                    }
                }
            }
            if resolved == tri {
                let mut output = Vec::new();
                output
                    .try_reserve_exact(size)
                    .map_err(|_| ConversionError::Range)?;
                for value in result {
                    output.push(value.ok_or(ConversionError::Range)?);
                }
                *self = trial;
                return Ok(output);
            }
            let Some(next) = next_precision(work_p) else {
                return Err(ConversionError::Range);
            };
            work_p = next;
        }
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
        let below_old = shapes(16, &smaller)?;
        assert_eq!(below_old.len(), 16);
        assert_eq!(
            below_old.last(),
            Some(&"0.0000000000000000999999999999995".parse::<D>()?)
        );
        assert_eq!(shapes(16, &D::from(15)), Err(ConversionError::Invalid));
        let large = shapes(17, &D::from(1_000_001))?;
        assert_eq!(large.len(), 17);
        assert_eq!(large.first(), Some(&D::new(5_000_005, 1)));
        assert_eq!(large.last(), Some(&D::new(4_999_925, 1)));
        Ok(())
    }
}
