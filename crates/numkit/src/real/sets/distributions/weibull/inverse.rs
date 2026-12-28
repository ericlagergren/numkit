//! Weibull quantiles from the smaller measured probability.

use super::super::quantiles;
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Given the smaller probability, enclose −ln(S). For a small CDF
/// p use −ln(1−p) = 2 atanh(p/(2−p)), whose argument is at most 1/3.
fn hazard(small: &Bounds, survival: bool, cx: &mut Context) -> Result<Bounds, RealError> {
    if survival {
        return Ok(small.ln_with(cx)?.try_neg()?);
    }
    let two = Bounds::singleton(Decimal::from(2))?;
    let denominator = two.sub_with(small, cx)?;
    let ratio = small.div_with(&denominator, cx)?;
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 4 * cx.precision() + 9;
    let mut meter = Meter::new(limits);
    let half = series::odd_series(&ratio, false, cx, &mut meter)?;
    Ok(half.add_with(&half, cx)?)
}

/// Evaluate exp(ln(scale) + ln(h)/shape). The intermediate power
/// need not fit the working exponent range.
fn endpoint(
    small: &Bounds,
    survival: bool,
    shape: &Decimal,
    scale: &Decimal,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let h = hazard(small, survival, cx)?;
    if *h.as_bounds().0 <= Decimal::ZERO {
        return Err(RealError::Unresolved);
    }
    let k = Bounds::singleton(shape.clone())?;
    let power = h.ln_with(cx)?.div_with(&k, cx)?;
    let base = Bounds::singleton(scale.clone())?.ln_with(cx)?;
    let log = base.add_with(&power, cx)?;
    Ok(log.exp_with(cx)?)
}

impl RealSet {
    /// Enclose the Weibull inverse CDF for measured probabilities in
    /// [0, 1). Zero maps to zero. Reaching one from the interior gives
    /// a partial ray unbounded above.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let image = p.weibull_inv_at(&Decimal::from(2), &Decimal::ONE, 16)?;
    /// let ray = PartialRange::AtLeast(Decimal::ZERO);
    /// assert_eq!(image, SetImage::Partial(ray));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Parameter and precision limits are as for [`Self::weibull_cdf_at`].
    /// A positive probability or hazard indistinguishable from zero
    /// gives [`RealError::Unresolved`]. Arithmetic and certification
    /// errors, including the [`crate::DecimalSum`] span for ball
    /// endpoints, propagate.
    pub fn weibull_inv_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.weibull_quantiles(shape, scale, precision, false)
    }

    /// Enclose decreasing Weibull inverse survival for probabilities
    /// in (0, 1]. One maps to zero. Pass small survival probabilities
    /// directly to avoid cancellation.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::weibull_inv_at`].
    pub fn weibull_isf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.weibull_quantiles(shape, scale, precision, true)
    }

    /// Allow extra places for amplification by a small shape and for
    /// the absolute stopping criterion in the odd-power series.
    fn weibull_quantiles(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        super::check(shape, scale, precision)?;
        let extra = shape.adjusted().saturating_neg().clamp(0, 512);
        let guard = usize::try_from(extra).map_err(|_| RealError::Limit)?;
        let digits = precision + 48 + guard;
        let work = digits + digits.div_ceil(2);
        quantiles::enclose(self, upper, precision, work, |small, survival, cx| {
            endpoint(small, survival, shape, scale, cx)
        })
    }
}
