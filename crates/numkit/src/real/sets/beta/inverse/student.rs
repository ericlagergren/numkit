//! Standard Student t quantiles via the symmetric beta law for even ν
//! and bracketed integral inversion for odd ν.

use super::{Endpoint, boundary, coordinate, direction};
use crate::{
    Context, Decimal, DecimalSum,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

mod odd;

/// Probability at the median.
const HALF: Decimal = Decimal::new(5, 1);
/// Largest distance from the median handled by the central expansion.
const SWITCH: Decimal = Decimal::new(78125, 7); // 1/128

/// Exact singleton for a small integer coefficient.
fn point(n: u32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Shift before rounding. A ball can have both endpoints much closer
/// than one working unit to the median.
fn shift(at: &Endpoint, mut cx: Context) -> Result<Decimal, RealError> {
    let (c, offset) = at;
    let delta = if offset.is_zero() {
        cx.sub(c, &HALF)
    } else {
        let mut sum = DecimalSum::new();
        sum.push(c)?;
        sum.push(offset)?;
        sum.push(&(-HALF))?;
        sum.finish_round(&mut cx)
    };
    if !delta.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(delta)
}

/// Put v = |t| / √(ν+t²). The central probability r = 2|p−1/2|
/// equals v M(v) where M(v) = Σ choose(2j,j) ((1−v²)/4)^j
/// over 0 ≤ j < m. Thus v ≤ r and v = r/M(v).
fn central(delta: Decimal, m: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let one = point(1)?;
    let r = Bounds::singleton(delta)?.mul_with(&point(2)?, cx)?;
    let mut v = Bounds::new(Decimal::ZERO, r.as_bounds().1.clone())?;
    // On [0,r], the derivative of r/M(v) lies in [0,1/64).
    // Each intersection retains the true root even if rounding stalls.
    for _ in 0..cx.precision() {
        let u = one.sub_with(&v.square_with(cx)?, cx)?;
        let mut sum = one.clone();
        for j in (1..m).rev() {
            let term = sum
                .mul_with(&u, cx)?
                .mul_with(&point(2 * j - 1)?, cx)?
                .div_with(&point(2 * j)?, cx)?;
            sum = one.add_with(&term, cx)?;
        }
        let next = r
            .div_with(&sum, cx)?
            .intersection(v.clone())
            .ok_or(RealError::Unresolved)?;
        if next == v {
            break;
        }
        v = next;
    }
    let complement = one.sub_with(&v.square_with(cx)?, cx)?;
    let scale = point(2 * m)?.div_with(&complement, cx)?.sqrt_with(cx)?;
    Ok(v.mul_with(&scale, cx)?)
}

/// For even ν outside the center, invert the smaller beta probability. At the
/// directed root z use t = √ν (z−1/2) / (√z √(1−z)). Separate roots
/// keep a tiny positive coordinate from underflowing in the product.
fn endpoint(
    at: &Endpoint,
    df: u32,
    upper: bool,
    high: bool,
    precision: usize,
) -> Result<Decimal, RealError> {
    let mut cx = Context::new(precision + 20).map_err(|_| RealError::Limit)?;
    let m = df / 2;
    let delta = shift(at, cx.with_rounding(direction(high ^ upper)))?;
    if delta.is_zero() {
        return Ok(Decimal::ZERO);
    }
    let negative = (delta < Decimal::ZERO) ^ upper;
    let (range, negate) = if !df.is_multiple_of(2) {
        let range = odd::magnitude(at, delta, df, high ^ negative, precision)?;
        (range, negative)
    } else if delta.abs() <= SWITCH {
        (central(delta.abs(), m, &mut cx)?, negative)
    } else {
        let (root, reflect) = coordinate(at, m, m, upper, cx.with_rounding(direction(high)))?;
        if root <= Decimal::ZERO || root >= Decimal::ONE || !root.is_finite() {
            return Err(RealError::Limit);
        }
        let z = Bounds::singleton(root)?;
        let w = point(1)?.sub_with(&z, &mut cx)?;
        let scale = point(2 * m)?.sqrt_with(&mut cx)?;
        let numerator = z
            .sub_with(&Bounds::singleton(HALF)?, &mut cx)?
            .mul_with(&scale, &mut cx)?;
        let denominator = z
            .sqrt_with(&mut cx)?
            .mul_with(&w.sqrt_with(&mut cx)?, &mut cx)?;
        (numerator.div_with(&denominator, &mut cx)?, reflect)
    };
    let range = if negate { range.try_neg()? } else { range };
    let (lo, hi) = range.into_bounds();
    let mut out = Context::new(precision)
        .map_err(|_| RealError::Limit)?
        .with_rounding(direction(high));
    let value = out.round(if high { &hi } else { &lo });
    if !value.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(value)
}

impl RealSet {
    /// Enclose the increasing standard Student t quantile for measured
    /// probabilities in (0, 1) and integer degrees of freedom. A measurement
    /// reaching zero or one from the interior has an unbounded partial
    /// image. A lone excluded endpoint has no image.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(p.student_t_inv_at(64, 16)?, SetImage::Defined(zero));
    /// let q = RealSet::from(Bounds::singleton(Decimal::new(25, 2))?);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(q.student_t_isf_at(1, 16)?, SetImage::Defined(one));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. Requires
    /// degrees of freedom from 1 through 64 and 1–128 significant digits.
    /// For odd degrees the working small tail must be at least 10^(−10¹²).
    /// Unsupported parameters and unrepresentable working coordinates give
    /// [`RealError::Limit`]. Failed bracketing gives [`RealError::Unresolved`].
    /// Arithmetic errors, including the [`DecimalSum`] span limit, propagate.
    pub fn student_t_inv_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.student_t_quantile(df, precision, false)
    }

    /// Enclose the decreasing inverse survival function of the standard
    /// Student t distribution using a measured probability in (0, 1).
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::student_t_inv_at`].
    pub fn student_t_isf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.student_t_quantile(df, precision, true)
    }

    /// Evaluate the requested tail, reversing endpoints for the survival function.
    fn student_t_quantile(
        &self,
        df: u32,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        if df > 64 || !(1..=128).contains(&precision) {
            return Err(RealError::Limit);
        }
        let Some((lo, hi, _)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        if boundary(&left, !upper)? || boundary(&right, upper)? {
            return Ok(SetImage::Undefined);
        }
        let bound = |at: &Endpoint, high| endpoint(at, df, upper, high, precision);
        match (boundary(&left, upper)?, boundary(&right, !upper)?) {
            (true, true) => Ok(SetImage::Partial(PartialRange::Entire)),
            (true, false) => Ok(SetImage::Partial(PartialRange::AtMost(bound(
                &right, true,
            )?))),
            (false, true) => Ok(SetImage::Partial(PartialRange::AtLeast(bound(
                &left, false,
            )?))),
            (false, false) => Ok(SetImage::Defined(Bounds::new(
                bound(&left, false)?,
                bound(&right, true)?,
            )?)),
        }
    }
}
