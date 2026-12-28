//! Log-normal quantiles via the validated standard normal inverse.

use super::super::quantiles;
use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Invert only the smaller probability. Keep the full directed normal
/// enclosure through a single multiply-add before exponentiation.
fn endpoint(
    small: &Bounds,
    survival: bool,
    mu: &Decimal,
    sigma: &Decimal,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let center = Bounds::singleton(mu.clone())?;
    if small.is_singleton() && *small.as_bounds().0 == Decimal::new(5, 1) {
        return Ok(center.exp_with(cx)?);
    }
    let p = RealSet::from(small.clone());
    let digits = cx.precision().min(4096);
    let image = if survival {
        p.normal_isf_at(digits)?
    } else {
        p.normal_inv_at(digits)?
    };
    let SetImage::Defined(z) = image else {
        return Err(RealError::Unresolved);
    };
    let spread = Bounds::singleton(sigma.clone())?;
    let log = z.mul_add_with(&spread, &center, cx)?;
    Ok(log.exp_with(cx)?)
}

impl RealSet {
    /// Enclose log-normal inverse CDF values on [0, 1). Probability
    /// zero gives zero. A set reaching one from the interior gives
    /// a partial ray unbounded above.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?);
    /// let range = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    /// let image = p.lognormal_inv_at(&Decimal::ZERO, &Decimal::ONE, 16)?;
    /// assert_eq!(image, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Parameter and precision limits match [`Self::lognormal_cdf_at`].
    /// Each strictly interior probability endpoint requiring inversion
    /// must give a standard normal quantile in [−64, 64]. A proven excess
    /// gives [`RealError::Limit`]. Inconclusive range checks can give
    /// [`RealError::Unresolved`]. Arithmetic and certification limits,
    /// including the [`crate::DecimalSum`] span for ball offsets, propagate.
    pub fn lognormal_inv_at(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.lognormal_quantiles(mu, sigma, precision, false)
    }

    /// Enclose log-normal inverse survival on (0, 1]. One gives zero.
    /// Small right-tail probabilities use the normal inverse survival
    /// function directly.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::lognormal_inv_at`].
    pub fn lognormal_isf_at(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.lognormal_quantiles(mu, sigma, precision, true)
    }

    /// Large standard deviations magnify uncertainty in z, especially
    /// when mu and sigma times z nearly cancel.
    fn lognormal_quantiles(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        super::check(mu, sigma, precision)?;
        let extra = sigma.adjusted().clamp(0, 512);
        let guard = usize::try_from(extra).map_err(|_| RealError::Limit)?;
        let work = precision + 32 + guard;
        quantiles::enclose(self, upper, precision, work, |small, survival, cx| {
            endpoint(small, survival, mu, sigma, cx)
        })
    }
}
