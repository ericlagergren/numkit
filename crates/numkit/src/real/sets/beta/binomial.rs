//! Binomial mass over measured probabilities and counts at measured levels.

use super::{Endpoint, coordinates};
use crate::{
    Context, Decimal, Rational, Rounding, Status,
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

/// C(n,k) x^k y^(n−k) is nondecreasing in both nonnegative coordinates.
/// With n ≤ 64 even the binomial numerator before division fits in u128.
fn mass(n: u32, k: u32, x: &Decimal, y: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let mut choose = 1u128;
    for j in 1..=k.min(n - k) {
        choose = choose * u128::from(n + 1 - j) / u128::from(j);
    }
    let mut value = Decimal::from(choose);
    for _ in 0..k {
        value = cx.mul(&value, x);
    }
    for _ in k..n {
        value = cx.mul(&value, y);
    }
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !value.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    if value.is_zero() {
        return Ok(Decimal::ZERO);
    }
    Ok(if value > Decimal::ONE {
        Decimal::ONE
    } else {
        value
    })
}

/// Enclose one endpoint and its mass. Compute the complement from
/// the original data, including tiny distances between a ball and one.
fn at(n: u32, k: u32, endpoint: &Endpoint, work: Context) -> Result<(Bounds, Bounds), RealError> {
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let (x, y) = coordinates(endpoint, &mut down)?;
    let (u, v) = coordinates(endpoint, &mut up)?;
    let lo = mass(n, k, &x, &y, down)?;
    let hi = mass(n, k, &u, &v, up)?;
    Ok((Bounds::new(x, u)?, Bounds::new(lo, hi)?))
}

/// The derivative in the open unit interval has the sign of k − n x.
/// Include the peak whenever outward rounding leaves its membership
/// possible. The minimum always occurs at an endpoint.
pub(super) fn envelope(
    n: u32,
    k: u32,
    l: &Endpoint,
    h: &Endpoint,
    work: Context,
) -> Result<Bounds, RealError> {
    let (left, a) = at(n, k, l, work)?;
    if l == h {
        return Ok(a);
    }
    let (right, b) = at(n, k, h, work)?;
    let mut result = a.hull(b);
    if k > 0 && k < n {
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        let lo = down.div(&Decimal::from(k), &Decimal::from(n));
        let hi = up.div(&Decimal::from(k), &Decimal::from(n));
        if &lo <= right.as_bounds().1 && left.as_bounds().0 <= &hi {
            let y = up.div(&Decimal::from(n - k), &Decimal::from(n));
            let peak = mass(n, k, &hi, &y, up)?;
            if &peak > result.as_bounds().1 {
                result = Bounds::new(result.into_bounds().0, peak)?;
            }
        }
    }
    Ok(result)
}

impl RealSet {
    /// Enclose Pr(X = k) for n Bernoulli trials with the same measured
    /// success probability. Clip to `[0, 1]` and include interior maxima.
    /// Counts outside 0 through n have zero mass.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let mass = Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?;
    /// assert_eq!(p.binomial_pmf_at(2, 1, 8)?, SetImage::Defined(mass));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires up to 64 trials and 1 through 4,096 significant digits.
    /// Excess work gives [`RealError::Limit`]. The measurement arithmetic
    /// limits of [`Self::binomial_cdf_at`] also apply.
    pub fn binomial_pmf_at(&self, n: u32, k: i64, precision: usize) -> Result<SetImage, RealError> {
        if n > 64 || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let result = if k < 0 || k > i64::from(n) {
            Bounds::singleton(Decimal::ZERO)?
        } else if n == 0 {
            Bounds::singleton(Decimal::ONE)?
        } else {
            let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
            let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
            envelope(n, k as u32, &lo, &hi, work)?.round_with(&mut out)?
        };
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(result))
        } else {
            SetImage::Defined(result)
        })
    }
}
