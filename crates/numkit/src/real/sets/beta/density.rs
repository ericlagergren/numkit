//! Beta density for fixed positive integer shapes.

use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

impl RealSet {
    /// Enclose the beta density on this measurement. The density is
    /// zero outside `[0, 1]`. At zero it is b if a = 1 and zero otherwise.
    /// At one it is a if b = 1 and zero otherwise. Every finite argument
    /// is defined, including measurements crossing a support boundary.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let density = Bounds::new(Decimal::ZERO, Decimal::new(15, 1))?;
    /// assert_eq!(x.beta_pdf_at(2, 2, 8)?, SetImage::Defined(density));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero shapes give [`RealError::Domain`]. Requires a + b − 1 ≤ 64
    /// and 1 through 4,096 significant digits. Excess work gives
    /// [`RealError::Limit`]. The measurement arithmetic limits of
    /// [`Self::binomial_pmf_at`] also apply.
    pub fn beta_pdf_at(&self, a: u32, b: u32, precision: usize) -> Result<SetImage, RealError> {
        if a == 0 || b == 0 {
            return Err(RealError::Domain);
        }
        if a > 64 || b > 65 - a || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        if matches!(self, Self::Empty) {
            return Ok(SetImage::Empty);
        }
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let Some((lo, hi, exterior)) = self.probability_range()? else {
            return Ok(SetImage::Defined(zero));
        };

        // f(x) = (n+1) Pr(Binomial(n,x) = a−1). Scale the working
        // envelope before the final rounding. The uniform case requires
        // no conversion of the measured endpoints.
        let n = a + b - 2;
        let mut density = if n == 0 {
            Bounds::singleton(Decimal::ONE)?
        } else {
            let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
            let mass = super::binomial::envelope(n, a - 1, &lo, &hi, work)?;
            let factor = Bounds::singleton(Decimal::from(n + 1))?;
            mass.mul_with(&factor, &mut work)?
        };
        if exterior {
            density = density.hull(zero);
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(density.round_with(&mut out)?))
    }
}
