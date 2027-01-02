//! Invert directed Poisson tails at measured cumulative or survival levels.

use super::{Endpoint, coordinates};
use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Least k with CDF(k) ≥ target or SF(k) ≤ target. The upper sentinel
/// 64 means no supported count qualifies. An ambiguous comparison
/// requests a tighter grid for both the target and the distribution.
fn search(
    rate: &RealSet,
    target: Bounds,
    upper: bool,
    precision: usize,
) -> Result<Option<u32>, RealError> {
    let (l, h) = target.as_bounds();
    let (mut first, mut end) = (0, 64);
    while first < end {
        let k = (first + end) / 2;
        let image = if upper {
            rate.poisson_sf_at(k, precision)?
        } else {
            rate.poisson_cdf_at(k, precision)?
        };
        let SetImage::Defined(tail) = image else {
            return Err(RealError::Unresolved);
        };
        let (a, b) = tail.as_bounds();
        let (qualifies, excluded) = if upper {
            (b <= l, a > h)
        } else {
            (a >= h, b < l)
        };
        if qualifies {
            end = k;
        } else if excluded {
            first = k + 1;
        } else {
            return Ok(None);
        }
    }
    if first == 64 {
        return Err(RealError::Limit);
    }
    Ok(Some(first))
}

/// For a positive rate only the exact open endpoint gives None.
/// The upward bound on a nonnegative coordinate is zero exactly when
/// the coordinate is zero, even when the downward bound underflows.
fn count(rate: &RealSet, level: &Endpoint, upper: bool) -> Result<Option<Decimal>, RealError> {
    for precision in [32, 80, 160] {
        let work = Context::new(precision).map_err(|_| RealError::Limit)?;
        let (p, q) = coordinates(level, &mut work.with_rounding(Rounding::Ceiling))?;
        if !p.is_finite() || !q.is_finite() {
            return Err(RealError::Limit);
        }
        if p.is_zero() || q.is_zero() {
            return Ok((p.is_zero() != upper).then_some(Decimal::ZERO));
        }
        let (a, b) = coordinates(level, &mut work.with_rounding(Rounding::Floor))?;
        // Compare on the smaller level. Both coordinates use the
        // original endpoint, preserving tiny distances from one.
        let reflect = p > Decimal::new(5, 1);
        let target = if reflect {
            Bounds::new(b, q)?
        } else {
            Bounds::new(a, p)?
        };
        if let Some(k) = search(rate, target, upper ^ reflect, precision)? {
            return Ok(Some(Decimal::from(k)));
        }
    }
    Err(RealError::Unresolved)
}

impl RealSet {
    /// Exact integer endpoint hull of Poisson quantiles for a fixed
    /// nonnegative rate and measured cumulative levels. Use the least
    /// k ≥ 0 with Pr(X ≤ k) ≥ level. At positive rates the domain is
    /// [0, 1). Approaching one gives a partial image unbounded above.
    /// At zero rate all levels in [0, 1] give zero.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let two = Bounds::singleton(Decimal::from(2))?;
    /// assert_eq!(p.poisson_inv(&Decimal::from(2))?, SetImage::Defined(two));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A negative or nonfinite rate gives [`RealError::Domain`].
    /// A finite count above 63 gives [`RealError::Limit`]. A comparison
    /// still ambiguous at 160 digits gives [`RealError::Unresolved`].
    /// Arithmetic limits of [`Self::poisson_cdf_at`] and the decimal
    /// sum span for ball endpoints propagate.
    pub fn poisson_inv(&self, rate: &Decimal) -> Result<SetImage, RealError> {
        self.poisson_counts(rate, false)
    }

    /// Exact integer endpoint hull of the least k ≥ 0 with Pr(X > k)
    /// at most the measured survival level. At positive rates the domain
    /// is (0, 1]. At zero rate all levels in [0, 1] give zero.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::poisson_inv`].
    pub fn poisson_isf(&self, rate: &Decimal) -> Result<SetImage, RealError> {
        self.poisson_counts(rate, true)
    }

    /// Least counts reaching each probability, from the upper tail if `upper`.
    fn poisson_counts(&self, rate: &Decimal, upper: bool) -> Result<SetImage, RealError> {
        if !rate.is_finite() || *rate < Decimal::ZERO {
            return Err(RealError::Domain);
        }
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let range = if rate.is_zero() {
            Bounds::singleton(Decimal::ZERO)?
        } else {
            let rate = Self::from(Bounds::singleton(rate.clone())?);
            let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
            let Some(min) = count(&rate, &left, upper)? else {
                return Ok(SetImage::Undefined);
            };
            if left == right {
                Bounds::singleton(min)?
            } else {
                let Some(max) = count(&rate, &right, upper)? else {
                    return Ok(SetImage::Partial(PartialRange::AtLeast(min)));
                };
                Bounds::new(min, max)?
            }
        };
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
