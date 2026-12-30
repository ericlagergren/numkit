//! Sine and cosine integrals over intervals and balls.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Common upper bound for nonnegative point arguments.
const LIMIT: Decimal = Decimal::new(128, 0);

/// Scalar kernels certify rounding in the chosen direction or refuse.
fn point(x: &Decimal, cosine: bool, work: &Context) -> Result<Bounds, RealError> {
    let bound = |mode| {
        let mut cx = work.with_rounding(mode);
        cx.clear_status();
        let y = if cosine { cx.ci(x) } else { cx.si(x) };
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

/// On the nonnegative half-axis, include each finite endpoint and the
/// first two applicable turns. Consecutive derivative lobes alternate
/// with decreasing absolute area due to the weight 1/t. For Ci, a = 0
/// denotes an open endpoint and only the upper result bound is used.
fn positive(
    a: &Decimal,
    b: &Decimal,
    cosine: bool,
    work: &mut Context,
) -> Result<Bounds, RealError> {
    let mut y = point(b, cosine, work)?;
    if a == b {
        return Ok(y);
    }
    if !cosine || !a.is_zero() {
        y = y.hull(point(a, cosine, work)?);
    }
    if *b <= Decimal::ONE {
        return Ok(y);
    }

    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let lower = down.frac_pi_2();
    let upper = up.frac_pi_2();
    // Both |sin(t)/t| and |cos(t)/t| are ≤ 1 throughout each
    // bracket, including the leftmost Ci turn near π/2.
    if !lower.is_finite() || !upper.is_finite() || lower < Decimal::ONE || lower > upper {
        return Err(RealError::Limit);
    }
    let mut turns = 0;
    let first = if cosine { 1 } else { 2 };
    // 82 × π/2 > 128. Odd multiples for Ci, even for Si.
    for k in (first..=81).step_by(2) {
        let multiplier = Decimal::from(k);
        let lo = down.mul(&lower, &multiplier);
        if lo > *b {
            break;
        }
        let hi = up.mul(&upper, &multiplier);
        if hi >= *a {
            let error = up.sub(&hi, &lo);
            let pad = Bounds::new(-&error, error)?;
            let turn = point(&lo, cosine, work)?;
            y = y.hull(turn.add_with(&pad, work)?);
            turns += 1;
            if turns == 2 {
                break;
            }
        }
    }
    Ok(y)
}

/// Reserve guard digits for argument projection and stationary values.
fn contexts(precision: usize) -> Result<(Context, Context), RealError> {
    if !(1..=256).contains(&precision) {
        return Err(RealError::Limit);
    }
    let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let out = Context::new(precision).map_err(|_| RealError::Limit)?;
    Ok((work, out))
}

impl RealSet {
    /// Enclose the sine integral Si(x) of sin(t)/t from zero to x,
    /// including interior extrema. The integrand at zero is one.
    ///
    /// # Errors
    ///
    /// Requires |x| ≤ 128 and 1 to 256 output digits. Unsupported
    /// work or undecided scalar rounding gives [`RealError::Limit`].
    /// Arithmetic failures propagate.
    pub fn si_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let (mut work, mut out) = contexts(precision)?;
        let outside = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => *i.as_bounds().0 < -LIMIT || *i.as_bounds().1 > LIMIT,
            Self::Ball(b) => *b.center() < -LIMIT || *b.center() > LIMIT || *b.radius() > LIMIT,
        };
        if outside {
            return Err(RealError::Limit);
        }
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if *lo < -LIMIT || *hi > LIMIT {
            return Err(RealError::Limit);
        }
        let range = if *lo >= Decimal::ZERO {
            positive(lo, hi, false, &mut work)?
        } else if *hi <= Decimal::ZERO {
            positive(&-hi, &-lo, false, &mut work)?.try_neg()?
        } else {
            let left = positive(&Decimal::ZERO, &-lo, false, &mut work)?;
            let right = positive(&Decimal::ZERO, hi, false, &mut work)?;
            left.try_neg()?.hull(right)
        };
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }

    /// Enclose the real cosine integral Ci(x) on the strictly positive
    /// part of the measurement. Approaching zero gives an image unbounded
    /// below. A nonpositive measurement has no defined values.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(4))?);
    /// // The upper bound includes the maximum at π/2.
    /// assert!(matches!(x.ci_at(12)?, SetImage::Partial(PartialRange::AtMost(y))
    ///         if y > Decimal::new(47, 2)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires x ≤ 128 on the valid part and 1 to 256 output digits.
    /// Unsupported work or undecided scalar rounding gives [`RealError::Limit`].
    /// A positive lower endpoint rounding to zero gives [`RealError::Unresolved`].
    /// Arithmetic failures propagate.
    pub fn ci_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let (mut work, mut out) = contexts(precision)?;
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        // Classify the original support before projection. Avoid rounding
        // an invalid negative endpoint, which may itself overflow.
        let (lo, hi) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (a, b) = i.as_bounds();
                if *b <= Decimal::ZERO {
                    return Ok(SetImage::Undefined);
                }
                let l = (*a > Decimal::ZERO).then(|| down.round(a));
                (l, up.round(b))
            }
            Self::Ball(ball) => {
                let (c, r) = (ball.center(), ball.radius());
                if *c <= -r {
                    return Ok(SetImage::Undefined);
                }
                let l = (c > r).then(|| down.sub(c, r));
                (l, up.add(c, r))
            }
        };
        if !hi.is_finite() || hi > LIMIT {
            return Err(RealError::Limit);
        }
        if let Some(lo) = lo {
            if lo <= Decimal::ZERO {
                return Err(RealError::Unresolved);
            }
            let y = positive(&lo, &hi, true, &mut work)?;
            Ok(SetImage::Defined(y.round_with(&mut out)?))
        } else {
            let y = positive(&Decimal::ZERO, &hi, true, &mut work)?;
            let high = y.round_with(&mut out)?.into_bounds().1;
            Ok(SetImage::Partial(PartialRange::AtMost(high)))
        }
    }
}
