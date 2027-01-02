//! Certified inversion of the directed integer-shape beta sums.

use super::{Endpoint, coordinates, point, tail};
use crate::{
    Context, Decimal, Rounding,
    real::{RealError, RealSet, SetImage},
};

mod fisher;
mod student;

/// A rounded trial point is sufficient if it lies strictly inside
/// the bracket. Otherwise the current grid cannot certify progress.
pub(super) fn midpoint(lo: &Decimal, hi: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    let sum = if lo.is_zero() {
        hi.clone()
    } else {
        cx.add(lo, hi)
    };
    let mid = cx.mul(&sum, &Decimal::new(5, 1));
    if !mid.is_finite() || mid <= *lo || mid >= *hi {
        return Err(RealError::Unresolved);
    }
    Ok(mid)
}

/// Invert F(x) = Iₓ(a,b) for a target t ≤ 1/2. The first a trials
/// succeeding implies at least a successes, so x^a ≤ F(x). The union
/// bound over all a-subsets gives F(x) ≤ C(n,a) x^a < 10^20 x^a for x > 0.
fn solve(t: Decimal, a: u32, b: u32, cx: Context) -> Result<Decimal, RealError> {
    if !t.is_finite() {
        return Err(RealError::Limit);
    }
    if t.is_zero() || (a == 1 && b == 1) {
        return Ok(t.with_sign(false));
    }
    let mut nearest = cx.with_rounding(Rounding::HalfEven);
    let floor = cx.with_rounding(Rounding::Floor);
    let mut ceiling = cx.with_rounding(Rounding::Ceiling);
    // ceil((adjusted(t) + 1) / a), retaining the full i64 exponent.
    let exponent = -(-t.adjusted() - 1).div_euclid(i64::from(a));
    let mut hi = Decimal::from_parts(false, 1u8.into(), exponent)?;
    let mut lo = Decimal::ZERO;
    let digits = cx.precision() as i64 - 12;
    for _ in 0..4 * (cx.precision() + 8) {
        if !lo.is_zero() {
            let width = ceiling.sub(&hi, &lo);
            if width.is_finite() && width.adjusted() < lo.adjusted() - digits {
                if cx.rounding == Rounding::Floor {
                    return Ok(lo);
                }
                return Ok(hi);
            }
        }
        let mid = midpoint(&lo, &hi, &mut nearest)?;
        let probe = point(mid.clone());
        let l = tail(&probe, a, b, false, floor)?;
        let h = tail(&probe, a, b, false, ceiling)?;
        if l == t && h == t {
            return Ok(mid);
        }
        if h <= t {
            lo = mid;
        } else if l >= t {
            hi = mid;
        } else {
            // A straddling trial may be an exact tie. Discard the two
            // outer quarters only after proving both new inequalities.
            let left = midpoint(&lo, &mid, &mut nearest)?;
            let right = midpoint(&mid, &hi, &mut nearest)?;
            if tail(&point(left.clone()), a, b, false, ceiling)? > t
                || tail(&point(right.clone()), a, b, false, floor)? < t
            {
                return Err(RealError::Unresolved);
            }
            lo = left;
            hi = right;
        }
    }
    Err(RealError::Unresolved)
}

/// Round up if `high` and down otherwise.
const fn direction(high: bool) -> Rounding {
    if high {
        Rounding::Ceiling
    } else {
        Rounding::Floor
    }
}

/// An exterior tangent ball can have its remaining endpoint written
/// as c ± r. For a clipped value in [0,1], rounding toward the opposite
/// endpoint reaches zero or one only at the exact boundary.
fn boundary(at: &Endpoint, one: bool) -> Result<bool, RealError> {
    let edge = if one { Decimal::ONE } else { Decimal::ZERO };
    if at.1.is_zero() {
        return Ok(at.0 == edge);
    }
    let mut cx = Context::DEFAULT.with_rounding(direction(!one));
    let x = cx.add(&at.0, &at.1);
    if !x.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(x == edge)
}

/// Invert the smaller probability, forming its complement from original
/// data. Retain the solved coordinate before reflection, so downstream
/// transforms can use a tiny 1 − x without subtracting x from one.
fn coordinate(
    at: &Endpoint,
    a: u32,
    b: u32,
    upper: bool,
    cx: Context,
) -> Result<(Decimal, bool), RealError> {
    let high = (cx.rounding == Rounding::Ceiling) ^ upper;
    let mut work = cx.with_rounding(direction(high));
    let (p, _) = coordinates(at, &mut work)?;
    let (target, reflect) = if p > Decimal::new(5, 1) {
        work.rounding = direction(!high);
        let (_, q) = coordinates(at, &mut work)?;
        (q, !upper)
    } else {
        (p, upper)
    };
    let (a, b) = if reflect { (b, a) } else { (a, b) };
    Ok((solve(target, a, b, work)?, reflect))
}

/// Reflection also reverses the root rounding direction.
fn quantile(
    at: &Endpoint,
    a: u32,
    b: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    let (root, reflect) = coordinate(at, a, b, upper, cx)?;
    Ok(if reflect {
        cx.sub(&Decimal::ONE, &root)
    } else {
        root
    })
}

impl RealSet {
    /// Enclose the increasing inverse of [`Self::regularized_beta_at`]
    /// on the part of the original probability measurement in [0, 1].
    /// Uses directed forward comparisons. The bounds need not be adjacent.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(6875, 4))?);
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// assert_eq!(p.regularized_beta_inv_at(2, 3, 8)?, SetImage::Defined(half));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 128 significant digits. A zero shape gives
    /// [`RealError::Domain`]. Shape and arithmetic limits are those of
    /// [`Self::regularized_beta_at`]. Inconclusive bracketing or exhaustion
    /// of the iteration budget gives [`RealError::Unresolved`].
    pub fn regularized_beta_inv_at(
        &self,
        a: u32,
        b: u32,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        if precision > 128 {
            return Err(RealError::Limit);
        }
        self.beta_image(a, b, precision, false, quantile)
    }

    /// Enclose the decreasing inverse of the upper probability. A small
    /// input is used directly, including when subtracting it from one
    /// would erase the tail at the working precision.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::regularized_beta_inv_at`].
    pub fn regularized_beta_complement_inv_at(
        &self,
        a: u32,
        b: u32,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        if precision > 128 {
            return Err(RealError::Limit);
        }
        self.beta_image(a, b, precision, true, quantile)
    }
}
