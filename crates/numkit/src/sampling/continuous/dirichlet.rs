//! Quantize normalized gamma draws onto a decimal simplex.

use alloc::vec::Vec;

use num_integer::Integer;
use num_traits::ToPrimitive;

use super::{BigUint, ConversionError, Decimal, Pcg32, shapes::check_shape};

/// Align positive gamma weights once and distribute 10^places units.
/// For ideal grid counts N w_i / W, the sum of fractional parts equals
/// N minus the sum of floors, an integer strictly below the dimension.
/// Awarding that many units by remainder rounds each count up or down
/// and never increments a count whose fractional part is zero.
fn apportion(weights: &[Decimal], places: usize) -> Result<Vec<Decimal>, ConversionError> {
    let base = weights
        .iter()
        .map(Decimal::exponent)
        .min()
        .ok_or(ConversionError::Invalid)?;
    let mut aligned = Vec::with_capacity(weights.len());
    let ten = BigUint::from(10u8);
    for weight in weights {
        let shift = weight.exponent().abs_diff(base);
        if shift > 4096 {
            return Err(ConversionError::Range);
        }
        aligned.push(weight.coefficient() * ten.pow(shift as u32));
    }
    let total: BigUint = aligned.iter().sum();
    let units = ten.pow(places as u32);
    let mut left = units.clone();
    let mut rows = Vec::with_capacity(weights.len());
    for (index, weight) in aligned.into_iter().enumerate() {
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
    /// Draw a quantized Dirichlet variate with 2–64 positive shapes.
    ///
    /// The continuous construction normalizes independent unit-scale
    /// gamma variates. This simulation uses one [`Self::gamma`] draw
    /// per coordinate in input order, with `places + 24` significant
    /// digits. It inherits the finite midpoint grid and the inverse
    /// solver's approximation error.
    ///
    /// Choose 1–72 **fractional places**. The returned components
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
    /// larger dimensions, unsupported places, shapes outside
    /// [10⁻¹⁶, 10⁶] or over 128 digits, an unresolved gamma inverse
    /// or a span of more than 4,096 between gamma coefficient exponents.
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
        if shapes.len() > 64 || !(1..=72).contains(&places) {
            return Err(ConversionError::Range);
        }
        for a in shapes {
            check_shape(a)?;
        }
        let mut trial = self.clone();
        let mut weights = Vec::with_capacity(shapes.len());
        for a in shapes {
            weights.push(trial.gamma(a, &Decimal::ONE, places + 24)?);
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
        assert_eq!(
            apportion(&[D::new(1, 4097), D::ONE], 1),
            Err(ConversionError::Range)
        );
        Ok(())
    }
}
