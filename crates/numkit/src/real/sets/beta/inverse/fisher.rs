//! Invert the standard Fisher F law with even degrees of freedom 2a and 2b.

use super::{Endpoint, coordinate, direction};
use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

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

/// For beta coordinate z, X = b z / (a (1−z)). Round the numerator
/// in the requested direction and the denominator in the other direction.
fn endpoint(
    at: &Endpoint,
    a: u32,
    b: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    if boundary(at, upper)? {
        return Ok(Decimal::ZERO);
    }
    let (root, reflect) = coordinate(at, a, b, upper, cx)?;
    if !root.is_finite() || root <= Decimal::ZERO || root >= Decimal::ONE {
        return Err(RealError::Limit);
    }
    let mut opposite = cx.with_rounding(direction(cx.rounding == Rounding::Floor));
    let (z, w) = if reflect {
        (cx.sub(&Decimal::ONE, &root), root)
    } else {
        (root.clone(), opposite.sub(&Decimal::ONE, &root))
    };
    let numerator = cx.mul(&Decimal::from(b), &z);
    let denominator = opposite.mul(&Decimal::from(a), &w);
    if !denominator.is_finite() || denominator <= Decimal::ZERO {
        return Err(RealError::Limit);
    }
    let x = cx.div(&numerator, &denominator);
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !x.is_finite() || x <= Decimal::ZERO || (cx.status() | opposite.status()).intersects(failed)
    {
        return Err(RealError::Limit);
    }
    Ok(x)
}

impl RealSet {
    /// Enclose the increasing Fisher F quantile at measured probabilities
    /// in [0, 1). At zero the result is zero. A measurement reaching one
    /// from below has a partial image unbounded above.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::singleton(Decimal::new(75, 2))?);
    /// let three = Bounds::singleton(Decimal::from(3))?;
    /// assert_eq!(p.f_inv_at(2, 2, 16)?, SetImage::Defined(three));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. Requires even
    /// degrees of freedom with sum at most 130 and 1–128 significant digits.
    /// Unsupported parameters or an unrepresentable working ratio give
    /// [`RealError::Limit`]. Inconclusive bracketing gives
    /// [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn f_inv_at(&self, df1: u32, df2: u32, precision: usize) -> Result<SetImage, RealError> {
        self.f_quantile(df1, df2, precision, false)
    }

    /// Enclose the decreasing Fisher F inverse survival function on (0, 1].
    /// Use small survival probabilities directly. At one the result is zero.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::f_inv_at`].
    pub fn f_isf_at(&self, df1: u32, df2: u32, precision: usize) -> Result<SetImage, RealError> {
        self.f_quantile(df1, df2, precision, true)
    }

    /// Enclose F quantiles, from the upper tail if `upper`.
    fn f_quantile(
        &self,
        df1: u32,
        df2: u32,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df1 == 0 || df2 == 0 {
            return Err(RealError::Domain);
        }
        if !df1.is_multiple_of(2)
            || !df2.is_multiple_of(2)
            || u64::from(df1) + u64::from(df2) > 130
            || !(1..=128).contains(&precision)
        {
            return Err(RealError::Limit);
        }
        let Some((lo, hi, partial)) = self.probability_range()? else {
            return Ok(self.outside_unit());
        };
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        // Only the open endpoint belongs to the closed-unit intersection.
        if boundary(&left, !upper)? {
            return Ok(SetImage::Undefined);
        }
        let (a, b) = (df1 / 2, df2 / 2);
        let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let low = endpoint(&left, a, b, upper, work.with_rounding(Rounding::Floor))?;
        if boundary(&right, !upper)? {
            let mut down = out.with_rounding(Rounding::Floor);
            let low = down.round(&low);
            if !low.is_finite() || down.status().intersects(Status::OVERFLOW) {
                return Err(RealError::Limit);
            }
            return Ok(SetImage::Partial(PartialRange::AtLeast(low)));
        }
        let high = endpoint(&right, a, b, upper, work.with_rounding(Rounding::Ceiling))?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
