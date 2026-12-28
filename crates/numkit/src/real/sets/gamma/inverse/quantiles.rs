//! Scaled gamma and even-degree chi-square quantiles.

use crate::{
    Decimal,
    real::{RealError, RealSet, SetImage},
};

/// Select the integer shape by exact decimal equality. A parameter
/// merely rounding to a supported integer is not sufficient.
fn integer_shape(shape: &Decimal, scale: &Decimal) -> Result<u32, RealError> {
    if !shape.is_finite()
        || !scale.is_finite()
        || *shape <= Decimal::ZERO
        || *scale <= Decimal::ZERO
    {
        return Err(RealError::Domain);
    }
    (1..=64u32)
        .find(|&n| Decimal::from(n) == *shape)
        .ok_or(RealError::Limit)
}

/// The gamma shape is df/2. Odd degrees require a different inverse.
const fn chi_shape(df: u32) -> Result<u32, RealError> {
    if df == 0 {
        return Err(RealError::Domain);
    }
    if df > 128 || !df.is_multiple_of(2) {
        return Err(RealError::Limit);
    }
    Ok(df / 2)
}

impl RealSet {
    /// Enclose inverse gamma CDF values on [0, 1) with fixed shape and
    /// scale. Zero maps to zero. A set reaching one from inside the
    /// domain gives a partial ray unbounded above.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let x = p.gamma_inv_at(&Decimal::ONE, &Decimal::from(2), 7)?;
    /// assert_eq!(x, p.chi_square_inv_at(2, 7)?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Requires integer shape 1 through 64 and 1 through 34 digits.
    /// Interior probability endpoints must be at least 10⁻¹⁰⁰⁰ from
    /// both 0 and 1. Work limits and unresolved comparisons propagate
    /// from [`Self::gamma_p_inv_at`], as do arithmetic errors including
    /// overflow while scaling a finite quantile.
    pub fn gamma_inv_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        let n = integer_shape(shape, scale)?;
        self.gamma_inverse(n, scale, precision, false)
    }

    /// Enclose decreasing gamma inverse survival on (0, 1]. Pass the
    /// small upper probability directly. One maps to zero.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::gamma_inv_at`].
    pub fn gamma_isf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        let n = integer_shape(shape, scale)?;
        self.gamma_inverse(n, scale, precision, true)
    }

    /// Enclose the chi-square inverse CDF on [0, 1) for fixed even
    /// degrees of freedom. Use gamma shape df/2 and scale two.
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. Odd degrees
    /// or more than 128 give [`RealError::Limit`]. The same probability
    /// and work limits apply as for [`Self::gamma_inv_at`].
    pub fn chi_square_inv_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(chi_shape(df)?, &Decimal::from(2), precision, false)
    }

    /// Enclose the chi-square inverse survival function on (0, 1].
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::chi_square_inv_at`].
    pub fn chi_square_isf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(chi_shape(df)?, &Decimal::from(2), precision, true)
    }
}
