//! Quantize normalized gamma draws onto a decimal simplex.

use alloc::vec::Vec;

use num_integer::Integer;
use num_traits::ToPrimitive;

use super::{BigUint, ConversionError, Decimal, Pcg32, shapes::check_shape};

/// Shorten empty exponent gaps without changing any apportionment decision.
///
/// Write N = 10^places and W = sum of weights. The floor comparisons
/// N w_i − k W and the residue comparisons N (w_i − w_j) − (k_i − k_j) W
/// have integer multipliers of magnitude at most 2N. For n weights with
/// at most m coefficient digits, choose g with 10^g > 2N n 10^m.
/// Across a gap of at least g places, the entire lower group is smaller
/// than one unit of the upper group in every comparison. If the upper
/// terms cancel exactly the lower terms decide. Thus replacing each such
/// gap by g preserves signs, including ties, regardless of the exponents.
fn align(weights: &[Decimal], places: usize) -> Result<Vec<(usize, BigUint)>, ConversionError> {
    let digits = weights
        .iter()
        .map(Decimal::precision)
        .max()
        .ok_or(ConversionError::Invalid)?;
    let gap = digits + places + weights.len().ilog10() as usize + 2;
    let mut indices: Vec<_> = (0..weights.len()).collect();
    indices.sort_unstable_by_key(|&i| weights[i].exponent());
    let mut previous = weights[indices[0]].exponent();
    let mut shift = 0usize;
    let ten = BigUint::from(10u8);
    let mut aligned = Vec::with_capacity(weights.len());
    for i in indices {
        let weight = &weights[i];
        let delta = weight.exponent().abs_diff(previous).min(gap as u64);
        previous = weight.exponent();
        shift = shift
            .checked_add(delta as usize)
            .ok_or(ConversionError::Range)?;
        aligned.push((i, weight.coefficient() * num_traits::Pow::pow(&ten, shift)));
    }
    Ok(aligned)
}

/// Align positive gamma weights once and distribute 10^places units.
/// For ideal grid counts N w_i / W, the sum of fractional parts equals
/// N minus the sum of floors, an integer strictly below the dimension.
/// Awarding that many units by remainder rounds each count up or down
/// and never increments a count whose fractional part is zero.
fn apportion(weights: &[Decimal], places: usize) -> Result<Vec<Decimal>, ConversionError> {
    let aligned = align(weights, places)?;
    let total: BigUint = aligned.iter().map(|(_, weight)| weight).sum();
    let units = num_traits::Pow::pow(BigUint::from(10u8), places);
    let mut left = units.clone();
    let mut rows = Vec::with_capacity(weights.len());
    for (index, weight) in aligned {
        let (count, residue) = (weight * &units).div_rem(&total);
        left -= &count;
        rows.push((index, count, residue));
    }
    rows.sort_unstable_by(|a, b| b.2.cmp(&a.2).then(a.0.cmp(&b.0)));
    for row in rows
        .iter_mut()
        .take(left.to_usize().ok_or(ConversionError::Range)?)
    {
        row.1 += 1u8;
    }
    rows.sort_unstable_by_key(|row| row.0);
    Ok(rows
        .into_iter()
        .map(|(_, count, _)| Decimal::raw(false, count.into(), -(places as i64)))
        .collect())
}

impl Pcg32 {
    /// Draw a quantized Dirichlet variate with at least two positive shapes.
    ///
    /// The continuous construction normalizes independent unit-scale
    /// gamma variates. This simulation uses one [`Self::gamma`] draw
    /// per coordinate in input order, with `places + 24` significant
    /// digits. It inherits the finite midpoint grid and the inverse
    /// solver's approximation error.
    ///
    /// Choose the number of **fractional places** so that the gamma
    /// inverse supports `places + 24` digits. With zero places the
    /// largest weight gets the entire unit. The returned components
    /// have exponent `-places` and sum to one exactly. Largest remainders
    /// get the last units, with earlier indices winning ties. Each
    /// component differs from its exact share of the guarded draws by
    /// less than one grid unit. This bound covers quantization only.
    /// The guarded weights are positive, but quantization can produce
    /// zero coordinates or a coordinate equal to one.
    ///
    /// Success consumes two raw words per component. An error leaves
    /// the stream unchanged, so repeating the same call repeats the
    /// failure.
    ///
    /// # Errors
    ///
    /// Nonfinite parameters give [`ConversionError::NonFinite`].
    /// Fewer than two components or a nonpositive shape gives
    /// [`ConversionError::Invalid`]. [`ConversionError::Range`] covers
    /// unsupported places, shapes outside [10⁻¹⁶, 10⁶] or over 128
    /// digits, an unresolved gamma inverse or alignment overflow.
    ///
    /// ```
    /// use numkit::{Decimal as D, sampling::Pcg32};
    /// let mut stream = Pcg32::new(42, 54)?;
    /// let mut replay = stream.clone();
    /// let alpha = [1, 2, 3].map(D::from);
    /// let shares = stream.dirichlet(&alpha, 6)?;
    /// assert!(shares.iter().all(|x| x.exponent() == -6));
    /// assert_eq!(shares.into_iter().sum::<D>(), D::ONE);
    /// replay.advance(6);
    /// assert_eq!(stream, replay);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn dirichlet(
        &mut self,
        shapes: &[Decimal],
        places: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        if shapes.len() < 2 {
            return Err(ConversionError::Invalid);
        }
        let precision = places.checked_add(24).ok_or(ConversionError::Range)?;
        for a in shapes {
            check_shape(a)?;
        }
        let mut trial = self.clone();
        let mut weights = Vec::with_capacity(shapes.len());
        for a in shapes {
            weights.push(trial.gamma(a, &Decimal::ONE, precision)?);
        }
        let shares = apportion(&weights, places)?;
        *self = trial;
        Ok(shares)
    }
}

#[cfg(test)]
mod tests {
    use super::{ConversionError, Decimal as D, apportion};

    #[test]
    fn ordered_ties_and_exponent_span() -> Result<(), ConversionError> {
        // Same numerical weights, three different coefficient exponents.
        let thirds = [D::ONE, D::new(100, 2), D::new(10, 1)];
        assert_eq!(apportion(&thirds, 1)?, [4, 3, 3].map(|x| D::new(x, 1)));
        let quarters = [D::ONE, D::ONE, D::ONE, D::ONE];
        assert_eq!(apportion(&quarters, 1)?, [3, 3, 2, 2].map(|x| D::new(x, 1)));
        assert_eq!(
            apportion(&quarters, 2)?,
            [25, 25, 25, 25].map(|x| D::new(x, 2))
        );
        let spread = [D::new(1, 4096), D::ONE];
        let pair = apportion(&spread, 72)?;
        assert_eq!(pair, [D::ZERO, D::ONE]);
        assert!(pair.iter().all(|x| x.exponent() == -72));
        // A positive tail breaks a half-unit tie in favor of the
        // lighter weight. Dropping it would award the unit to index 0.
        let tied = [D::from(3), D::ONE];
        assert_eq!(apportion(&tied, 1)?, [8, 2].map(|x| D::new(x, 1)));
        let tiny = D::from_parts(false, 1u8.into(), -crate::MAX_EXPONENT)?;
        let perturbed = [D::from(3), D::ONE, tiny, D::new(1, 4097)];
        assert_eq!(
            apportion(&perturbed, 1)?,
            [7, 3, 0, 0].map(|x| D::new(x, 1))
        );
        // An infinitesimal tail also changes the floors when both
        // ideal shares used to be integers. Both units are restored.
        let whole = [D::ONE, D::new(1, 4097), D::ONE];
        assert_eq!(apportion(&whole, 1)?, [5, 0, 5].map(|x| D::new(x, 1)));
        Ok(())
    }
}
