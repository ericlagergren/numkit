//! Chi-square tails with integer degrees of freedom on measured arguments.

use numkit::{Context, Decimal};

use crate::{Bounds, PartialRange, RealError, RealSet, SetImage};

impl RealSet {
    /// Enclose the chi-square cumulative probability Pr(X ≤ x).
    /// The argument x is measured, with fixed integer degrees of freedom.
    /// Every nonpositive argument gives zero, including on a measurement
    /// that also contains positive arguments.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit_real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ZERO)?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(x.chi_square_cdf_at(3, 16)?, SetImage::Defined(zero));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. More than
    /// 128 degrees of freedom, precision outside 1 through 256 digits
    /// or a representable upper bound above 128 gives [`RealError::Limit`].
    /// Measurement arithmetic and gamma certification errors propagate.
    pub fn chi_square_cdf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.chi_square_tail(df, precision, false)
    }

    /// Enclose the strict chi-square survival probability Pr(X > x).
    /// Use the upper gamma probability directly at x/2. Every
    /// nonpositive argument gives one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::chi_square_cdf_at`].
    pub fn chi_square_sf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.chi_square_tail(df, precision, true)
    }

    /// Negative arguments contribute the same probability as zero.
    /// Classify the original measurement before rounding or scaling.
    fn chi_square_tail(
        &self,
        df: u32,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        if df > 128 || !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let x = match self.gamma_input(&mut work)? {
            SetImage::Empty => return Ok(SetImage::Empty),
            SetImage::Undefined => {
                let value = if upper { Decimal::ONE } else { Decimal::ZERO };
                return Ok(SetImage::Defined(Bounds::singleton(value)?));
            }
            SetImage::Defined(x) | SetImage::Partial(PartialRange::Bounded(x)) => x,
            SetImage::Partial(_) => return Err(RealError::Unresolved),
        };
        if *x.as_bounds().1 > Decimal::from(128) {
            return Err(RealError::Limit);
        }
        // Divide the outward interval, keeping both directed results
        // even if the lower one underflows to zero. Gamma uses a fresh
        // context and its own status checks.
        let two = Bounds::singleton(Decimal::from(2))?;
        let half = Self::from(x.div_with(&two, &mut work)?);
        let n = df / 2;
        match (df.is_multiple_of(2), upper) {
            (true, false) => half.gamma_p_at(n, precision),
            (true, true) => half.gamma_q_at(n, precision),
            (false, false) => half.gamma_p_half_at(n, precision),
            (false, true) => half.gamma_q_half_at(n, precision),
        }
    }
}
