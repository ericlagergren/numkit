//! Scaled gamma and integer-degree chi-square quantiles.

use crate::{
    Decimal,
    real::{RealError, RealSet, SetImage},
};

/// Share exact half-step recognition with the CDF.
fn degrees(shape: &Decimal, scale: &Decimal) -> Result<u32, RealError> {
    if !shape.is_finite()
        || !scale.is_finite()
        || *shape <= Decimal::ZERO
        || *scale <= Decimal::ZERO
    {
        return Err(RealError::Domain);
    }
    super::super::distribution::twice_shape(shape)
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
    /// let y = p.gamma_inv_at(&Decimal::new(5, 1), &Decimal::from(2), 7)?;
    /// assert_eq!(y, p.chi_square_inv_at(1, 7)?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Requires shape 1/2 through 64 in half steps and 1 through 34 digits.
    /// Interior probability endpoints must be at least 10⁻¹⁰⁰⁰ from
    /// both 0 and 1. Exceeding a limit gives [`RealError::Limit`].
    /// A stalled bracket gives [`RealError::Unresolved`]. Arithmetic
    /// errors propagate, including overflow while scaling a finite quantile.
    pub fn gamma_inv_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.gamma_inverse(degrees(shape, scale)?, scale, precision, false)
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
        self.gamma_inverse(degrees(shape, scale)?, scale, precision, true)
    }

    /// Enclose the chi-square inverse CDF on [0, 1) for fixed integer
    /// degrees of freedom. Use gamma shape df/2 and scale two.
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. More than
    /// 128 gives [`RealError::Limit`]. The same probability
    /// and work limits apply as for [`Self::gamma_inv_at`].
    pub fn chi_square_inv_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(df, &Decimal::from(2), precision, false)
    }

    /// Enclose the chi-square inverse survival function on (0, 1].
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::chi_square_inv_at`].
    pub fn chi_square_isf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_inverse(df, &Decimal::from(2), precision, true)
    }
}
