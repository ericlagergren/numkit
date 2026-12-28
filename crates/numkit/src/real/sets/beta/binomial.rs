//! Integer quantiles for a fixed rational binomial law and measured levels.

use super::Endpoint;
use crate::{
    Context, Decimal, Rational, Status,
    discrete::Binomial,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// A terminating level on this grid has denominator dividing 10^16384,
/// less than 2^65536, the quantile denominator budget. Bound both input
/// terms before aligning decimals or constructing powers of ten.
fn level((c, offset): Endpoint) -> Result<Rational, RealError> {
    for term in [&c, &offset] {
        if !term.is_zero() && (term.scale() > 16_384 || term.adjusted() > 16_384) {
            return Err(RealError::Limit);
        }
    }
    let value = if offset.is_zero() {
        c
    } else if c.is_zero() {
        offset
    } else {
        // The exact sum is in [0,1], so at most 16,385 digits are
        // needed even when a clipped ball touches one from above.
        let mut cx = Context::new(16_385).map_err(|_| RealError::Limit)?;
        let sum = cx.add(&c, &offset);
        if !sum.is_finite() || cx.status().intersects(Status::INEXACT) {
            return Err(RealError::Limit);
        }
        sum
    };
    Ok(value.to_rational()?)
}

/// Complement only after exact conversion, preserving either side of a
/// jump. The first k with SF(k) ≤ q is the first with CDF(k) ≥ 1−q.
fn count(law: &Binomial, at: Endpoint, upper: bool) -> Result<Decimal, RealError> {
    let q = level(at)?;
    let target = if upper { Rational::ONE - q } else { q };
    Ok(Decimal::from(law.quantile(&target)?))
}

impl RealSet {
    /// Exact integer endpoint hull of binomial quantiles for measured
    /// levels in [0, 1]. Each quantile is the first support count k
    /// satisfying Pr(X ≤ k) ≥ level under the fixed law.
    ///
    /// ```
    /// use numkit::{Decimal, Rational, discrete::Binomial};
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let law = Binomial::new(3, Rational::new(1, 2)?)?;
    /// let levels = RealSet::from(Bounds::new(Decimal::new(5, 1), Decimal::new(6, 1))?);
    /// let counts = Bounds::new(Decimal::ONE, Decimal::from(2))?;
    /// assert_eq!(levels.binomial_quantile(&law)?, SetImage::Defined(counts));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// For a nonconstant law the nonzero decimal terms of each clipped
    /// endpoint must have stored scale and adjusted exponent at most
    /// 16,384. Excess work gives [`RealError::Limit`]. Arithmetic errors
    /// propagate. The law carries its own [`Binomial`] limits.
    pub fn binomial_quantile(&self, law: &Binomial) -> Result<SetImage, RealError> {
        self.binomial_counts(law, false)
    }

    /// Exact integer endpoint hull of inverse survival counts. Each is
    /// the first support count k satisfying Pr(X > k) ≤ level. A level
    /// of zero selects the last support count and one selects the first.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::binomial_quantile`].
    pub fn binomial_isf(&self, law: &Binomial) -> Result<SetImage, RealError> {
        self.binomial_counts(law, true)
    }

    /// Least counts reaching each probability, from the upper tail if `upper`.
    fn binomial_counts(&self, law: &Binomial, upper: bool) -> Result<SetImage, RealError> {
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let (min, max) = law.support();
        let range = if min == max {
            Bounds::singleton(Decimal::from(min))?
        } else {
            let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
            Bounds::new(count(law, left, upper)?, count(law, right, upper)?)?
        };
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
