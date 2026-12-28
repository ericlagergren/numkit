//! Measured normalized Fresnel integrals, including stationary values.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Both scalar kernels use directed series bounds and refuse undecided
/// rounding. Use a fresh status for each direction. Underflow is allowed.
fn point(x: &Decimal, sine: bool, work: &Context) -> Result<Bounds, RealError> {
    let bound = |mode| {
        let mut cx = work.with_rounding(mode);
        cx.clear_status();
        let y = if sine {
            cx.fresnel_s(x)
        } else {
            cx.fresnel_c(x)
        };
        let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
        if !y.is_finite() || cx.status().intersects(failed) {
            return Err(RealError::Limit);
        }
        Ok(y)
    };
    Ok(Bounds::new(
        bound(Rounding::Floor)?,
        bound(Rounding::Ceiling)?,
    )?)
}

/// A stationary point is √m. Both derivatives have absolute value ≤ 1,
/// so a bound at its rounded lower endpoint needs at most one bracket
/// width of padding on each side to enclose the exact stationary value.
fn stationary(m: &Decimal, sine: bool, work: &mut Context) -> Result<Bounds, RealError> {
    let lo = work.sqrt_round(m, Rounding::Floor);
    let hi = work.sqrt_round(m, Rounding::Ceiling);
    let y = point(&lo, sine, work)?;
    if lo == hi {
        return Ok(y);
    }
    let error = work.with_rounding(Rounding::Ceiling).sub(&hi, &lo);
    Ok(y.add_with(&Bounds::new(-&error, error)?, work)?)
}

/// On x ≥ 0 the stationary squares are odd for C and even for S.
/// In u = x², successive lobes alternate with the same absolute profile
/// times a decreasing weight 1/(2√u). Later extrema lie between the
/// first two. An outward square may include an extra turn at either end,
/// which only widens the range being enclosed.
fn positive(a: &Decimal, b: &Decimal, sine: bool, work: &mut Context) -> Result<Bounds, RealError> {
    let mut range = point(a, sine, work)?;
    if a == b {
        return Ok(range);
    }
    range = range.hull(point(b, sine, work)?);
    let lo = work.with_rounding(Rounding::Floor).mul(a, a);
    let hi = work.with_rounding(Rounding::Ceiling).mul(b, b);
    let first = if sine { 2 } else { 1 };
    let mut turns = 0;
    for k in (first..=256).step_by(2) {
        let m = Decimal::from(k);
        if m > hi {
            break;
        }
        if m >= lo {
            range = range.hull(stationary(&m, sine, work)?);
            turns += 1;
            if turns == 2 {
                break;
            }
        }
    }
    Ok(range)
}

impl RealSet {
    /// Enclose the normalized Fresnel integral C(x) of cos(πt²/2) from
    /// zero to x over a measurement, including its interior extrema.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(2))?);
    /// // C reaches its maximum at x = 1, between the endpoints.
    /// assert!(matches!(x.fresnel_c_at(12)?, SetImage::Defined(y)
    ///         if y.contains(Decimal::new(77, 2))));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires |x| ≤ 16 and 1 to 256 significant digits. Unsupported
    /// work or undecided scalar rounding gives [`RealError::Limit`].
    /// Decimal arithmetic failures propagate.
    pub fn fresnel_c_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.fresnel(precision, false)
    }

    /// Enclose the normalized Fresnel integral S(x) of sin(πt²/2) from
    /// zero to x over a measurement, including its interior extrema.
    ///
    /// # Errors
    ///
    /// Requires |x| ≤ 16 and 1 to 256 significant digits. Unsupported
    /// work or undecided scalar rounding gives [`RealError::Limit`].
    /// Decimal arithmetic failures propagate.
    pub fn fresnel_s_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.fresnel(precision, true)
    }

    /// Check the original components before rounding large exponents.
    /// Both functions are odd, so reflect negative inputs before searching
    /// for turns and reverse the resulting bounds when negating.
    fn fresnel(&self, precision: usize, sine: bool) -> Result<SetImage, RealError> {
        const LIMIT: Decimal = Decimal::new(16, 0);
        if !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let outside = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => *i.as_bounds().0 < -LIMIT || *i.as_bounds().1 > LIMIT,
            Self::Ball(b) => *b.center() < -LIMIT || *b.center() > LIMIT || *b.radius() > LIMIT,
        };
        if outside {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if *lo < -LIMIT || *hi > LIMIT {
            return Err(RealError::Limit);
        }
        let range = if *lo >= Decimal::ZERO {
            positive(lo, hi, sine, &mut work)?
        } else if *hi <= Decimal::ZERO {
            positive(&-hi, &-lo, sine, &mut work)?.try_neg()?
        } else {
            let left = positive(&Decimal::ZERO, &-lo, sine, &mut work)?;
            let right = positive(&Decimal::ZERO, hi, sine, &mut work)?;
            left.try_neg()?.hull(right)
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}
