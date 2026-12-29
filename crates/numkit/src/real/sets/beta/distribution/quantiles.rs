//! Inverse beta probabilities via the bounded Fisher F root bracket.

use super::{Endpoint, Law, point, project, shapes};
use crate::{
    Context, Decimal,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// The probability where the smaller tail changes sides.
const HALF: Decimal = Decimal::new(5, 1);

/// Select the smaller probability and whether to return its reflected
/// root. The reflected root decreases with this probability, reversing
/// the direction in which the argument must be rounded.
fn target(
    at: &Endpoint,
    upper: bool,
    high: bool,
    cx: &mut Context,
) -> Result<(Decimal, bool), RealError> {
    let (p, q) = project(at, cx)?;
    let (small, reflect) = if *p.as_bounds().1 > HALF {
        (q, !upper)
    } else {
        (p, upper)
    };
    if small.contains_zero() && small.is_singleton() {
        return Ok((Decimal::ZERO, reflect));
    }
    // Even the lower bound must pass, including when the requested
    // argument rounds up to the cutoff or underflows before inversion.
    let (lo, hi) = small.round_with(cx)?.into_bounds();
    if lo <= Decimal::ZERO || lo.adjusted() < -1_000_000_000_000 {
        return Err(RealError::Limit);
    }
    Ok((if high ^ reflect { hi } else { lo }, reflect))
}

/// For an F(i,j) quantile X the beta coordinate is iX/(iX+j).
/// After reflection use the complementary weight directly, even if
/// rounding the other coordinate to the target grid would give one.
fn solve(
    (q, reflect): (Decimal, bool),
    i: u32,
    j: u32,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    if q.is_zero() {
        return point(u32::from(reflect));
    }
    let (i, j) = if reflect { (j, i) } else { (i, j) };
    let x = Law::new(i, j, cx)?.solve(q, cx)?;
    let u = point(i)?.mul_with(&x, cx)?;
    let v = point(j)?;
    let total = u.add_with(&v, cx)?;
    let weight = if reflect { v } else { u };
    let z = weight.div_with(&total, cx)?;
    z.intersection(Bounds::new(Decimal::ZERO, Decimal::ONE)?)
        .ok_or(RealError::Unresolved)
}

impl RealSet {
    /// Enclose increasing beta quantiles at measured probabilities.
    /// Both endpoints of [0, 1] are included, with quantiles 0 and 1.
    /// Measurements crossing a boundary give bounded partial images.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let half = Decimal::new(5, 1);
    /// let range = Bounds::new(Decimal::ZERO, half.clone())?;
    /// let p = RealSet::from(range.clone());
    /// assert_eq!(p.beta_inv_at(&half, &half, 16)?, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Use the exact shape limits of [`Self::beta_cdf_at`] and 1 through
    /// 128 digits. Two integers use [`Self::regularized_beta_inv_at`].
    /// Otherwise each interior endpoint needs a smaller probability
    /// of at least 10^(−10¹²). Insufficient precision or work range gives
    /// [`RealError::Limit`], an inconclusive bracket gives
    /// [`RealError::Unresolved`], and arithmetic failures propagate.
    pub fn beta_inv_at(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_quantiles(a, b, precision, false)
    }

    /// Enclose the decreasing inverse beta survival function. A survival
    /// probability of zero gives one and a probability of one gives zero.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::beta_inv_at`].
    pub fn beta_isf_at(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.beta_quantiles(a, b, precision, true)
    }

    /// Map a measured probability through the inverse CDF or survival.
    fn beta_quantiles(
        &self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        let (i, j) = shapes(a, b, precision)?;
        if precision > 128 {
            return Err(RealError::Limit);
        }
        if i.is_multiple_of(2) && j.is_multiple_of(2) {
            return if upper {
                self.regularized_beta_complement_inv_at(i / 2, j / 2, precision)
            } else {
                self.regularized_beta_inv_at(i / 2, j / 2, precision)
            };
        }
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let mut work = Context::new(precision + 52).map_err(|_| RealError::Limit)?;
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        let low = target(&left, upper, false, &mut work)?;
        let high = target(&right, upper, true, &mut work)?;
        let range = if low == high {
            solve(low, i, j, &mut work)?
        } else {
            let l = solve(low, i, j, &mut work)?.into_bounds().0;
            let h = solve(high, i, j, &mut work)?.into_bounds().1;
            Bounds::new(l, h)?
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = range.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
