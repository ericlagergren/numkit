//! Scale-family gamma probabilities and shared chi-square dispatch.

mod half_density;

use crate::{
    Context, Decimal,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Recognize the supported half steps by exact comparisons. Multiplying
/// a user parameter in a finite context could round it onto a half step.
pub(super) fn twice_shape(shape: &Decimal) -> Result<u32, RealError> {
    let value = |n: u32| Decimal::new(5 * i128::from(n), 1);
    let mut lo = 1u32;
    let mut hi = 128u32;
    while lo < hi {
        let mid = lo.midpoint(hi);
        if value(mid) < *shape {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if value(lo) == *shape {
        Ok(lo)
    } else {
        Err(RealError::Limit)
    }
}

impl RealSet {
    /// Enclose the gamma cumulative probability Pr(X ≤ x) on measured
    /// arguments for fixed positive finite shape and scale. Nonpositive
    /// arguments have probability zero.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet};
    /// let x = RealSet::from(Bounds::singleton(Decimal::from(3))?);
    /// let shape = Decimal::new(15, 1);
    /// let cdf = x.gamma_cdf_at(&shape, &Decimal::from(2), 16)?;
    /// assert_eq!(cdf, x.chi_square_cdf_at(3, 16)?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Integer shapes 1 through 64 support 1 through 4,096 digits.
    /// Shapes n + 1/2 with n from 0 through 63 require 1 through 256
    /// digits and an outward upper bound on x/scale at most 64.
    /// Other shapes or work outside these bounds give [`RealError::Limit`].
    /// Measurement, scaling and certification errors propagate.
    pub fn gamma_cdf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.gamma_distribution(shape, scale, precision, false)
    }

    /// Enclose strict gamma survival Pr(X > x) directly through the
    /// upper regularized gamma tail. Nonpositive arguments give one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::gamma_cdf_at`].
    pub fn gamma_sf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.gamma_distribution(shape, scale, precision, true)
    }

    /// Validate the parameters before inspecting the input measurement.
    fn gamma_distribution(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if !shape.is_finite()
            || !scale.is_finite()
            || *shape <= Decimal::ZERO
            || *scale <= Decimal::ZERO
        {
            return Err(RealError::Domain);
        }
        let df = twice_shape(shape)?;
        let max = if df.is_multiple_of(2) { 4096 } else { 256 };
        if !(1..=max).contains(&precision) {
            return Err(RealError::Limit);
        }
        self.scaled_gamma_tail(df, scale, precision, upper, None)
    }

    /// Apply the additional unscaled chi-square argument limit before
    /// division when supplied. Twice the shape is an integer in 1..=128.
    pub(super) fn scaled_gamma_tail(
        &self,
        df: u32,
        scale: &Decimal,
        precision: usize,
        upper: bool,
        max_argument: Option<u32>,
    ) -> Result<SetImage, RealError> {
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
        if let Some(limit) = max_argument
            && *x.as_bounds().1 > Decimal::from(limit)
        {
            return Err(RealError::Limit);
        }
        // Keep both directed results even when the lower one underflows
        // to zero. Each gamma kernel checks its own precision and domain.
        let divisor = Bounds::singleton(scale.clone())?;
        let unit = Self::from(x.div_with(&divisor, &mut work)?);
        let n = df / 2;
        match (df.is_multiple_of(2), upper) {
            (true, false) => unit.gamma_p_at(n, precision),
            (true, true) => unit.gamma_q_at(n, precision),
            (false, false) => unit.gamma_p_half_at(n, precision),
            (false, true) => unit.gamma_q_half_at(n, precision),
        }
    }
}

impl RealSet {
    /// Enclose the gamma density for a fixed shape and positive
    /// finite scale. Negative arguments have density zero. At zero use
    /// 1/scale for shape one and zero for larger shapes. For shape 1/2
    /// exclude the singular point zero. Approaching it from the right
    /// gives an unbounded partial range.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// let pdf = x.gamma_pdf_at(&Decimal::ONE, &Decimal::from(2), 16)?;
    /// assert_eq!(pdf, SetImage::Defined(half));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Integer shapes 1 through 64 support 1 through 4,096 digits.
    /// Shapes n + 1/2 with n from 0 through 63 support 1 through 256.
    /// Unsupported parameters, working overflow or failed certification
    /// give [`RealError::Limit`]. A positive ball endpoint still projected
    /// to zero at 8192 digits in the half-integer case gives
    /// [`RealError::Unresolved`]. Measurement and scaling errors propagate.
    pub fn gamma_pdf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        if !shape.is_finite()
            || !scale.is_finite()
            || *shape <= Decimal::ZERO
            || *scale <= Decimal::ZERO
        {
            return Err(RealError::Domain);
        }
        let df = twice_shape(shape)?;
        if !df.is_multiple_of(2) {
            return half_density::density(self, df / 2, scale, precision);
        }
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 36).map_err(|_| RealError::Limit)?;
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let (x, exterior) = match self.gamma_input(&mut work)? {
            SetImage::Empty => return Ok(SetImage::Empty),
            SetImage::Undefined => return Ok(SetImage::Defined(zero)),
            SetImage::Defined(x) => (x, false),
            SetImage::Partial(PartialRange::Bounded(x)) => (x, true),
            SetImage::Partial(_) => return Err(RealError::Unresolved),
        };
        let unit = x.div_with(&Bounds::singleton(scale.clone())?, &mut work)?;
        let mut range = super::mass::envelope(df / 2 - 1, &unit, scale, work)?;
        if exterior {
            range = range.hull(zero);
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }

    /// Enclose the chi-square density with fixed integer degrees of freedom.
    /// This is the gamma density with shape df/2 and scale two.
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. More than
    /// 128 degrees of freedom gives [`RealError::Limit`]. Precision
    /// and arithmetic limits are those of [`Self::gamma_pdf_at`].
    pub fn chi_square_pdf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        if df > 128 {
            return Err(RealError::Limit);
        }
        let shape = Decimal::new(5 * i128::from(df), 1);
        self.gamma_pdf_at(&shape, &Decimal::from(2), precision)
    }
}
