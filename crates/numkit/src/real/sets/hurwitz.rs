//! Hurwitz zeta of a fixed real order and a measured positive shift.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Limit at a = 0 from above for order zero.
const HALF: Decimal = Decimal::new(5, 1);

/// Keep the order and original interval endpoints exact on entry to the
/// scalar kernel. In particular, do not round the order across the pole.
fn endpoint(s: &Decimal, a: &Decimal, mut out: Context) -> Result<Decimal, RealError> {
    if !a.is_finite() || *a <= Decimal::ZERO || a.adjusted().unsigned_abs() > 1000 {
        return Err(RealError::Limit);
    }
    let y = out.hurwitz_zeta(s, a);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || out.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// At order zero the continuous extension is 1/2 − a. Translate the
/// center before adding the signed radius to preserve tiny deviations
/// from one half. When the original set meets zero the upper bound is
/// exactly one half, approached from below.
fn linear(
    center_or_upper: &Decimal,
    lower: Option<&Decimal>,
    radius: &Decimal,
    mut down: Context,
    mut up: Context,
) -> Result<SetImage, RealError> {
    let left = down.sub(&HALF, center_or_upper);
    let lo = down.sub(&left, radius);
    if let Some(a) = lower {
        let right = up.sub(&HALF, a);
        let hi = up.add(&right, radius);
        return Ok(SetImage::Defined(Bounds::new(lo, hi)?));
    }
    Ok(SetImage::Partial(PartialRange::Bounded(Bounds::new(
        lo, HALF,
    )?)))
}

impl RealSet {
    /// Enclose Hurwitz zeta ζ(s, a) for a fixed real order s and the
    /// strictly positive part of the measured shift a. The function is
    /// decreasing in a, including for 0 < s < 1. Approaching zero gives
    /// an upper-unbounded image for s > 0 and a finite supremum 1/2
    /// for s = 0.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let a = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// // ζ(2, 1) is the minimum. The upper limit at 0 is infinite.
    /// assert!(matches!(a.hurwitz_zeta_at(&Decimal::from(2), 12)?,
    ///         SetImage::Partial(PartialRange::AtLeast(y))
    ///         if y == Decimal::new(164493406684, 11)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonfinite or negative orders and the pole s = 1 give
    /// [`RealError::Domain`]. Requires s ≤ 64 and a positive precision.
    /// At positive orders the order and each required positive shift
    /// endpoint must have adjusted exponents in −1000..=1000.
    /// Unsupported work or unresolved scalar rounding gives
    /// [`RealError::Limit`]. Decimal arithmetic failures propagate.
    pub fn hurwitz_zeta_at(&self, s: &Decimal, precision: usize) -> Result<SetImage, RealError> {
        if !s.is_finite() || *s < Decimal::ZERO || *s == Decimal::ONE {
            return Err(RealError::Domain);
        }
        if !(1..=Context::MAX_PRECISION).contains(&precision)
            || *s > Decimal::from(64)
            || (!s.is_zero() && s.adjusted() < -1000)
        {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let down = out.with_rounding(Rounding::Floor);
        let up = out.with_rounding(Rounding::Ceiling);
        // Exact comparisons distinguish contact with zero from underflow.
        // A missing lower endpoint represents a partial domain (0, hi].
        let (lo, hi) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (a, b) = i.as_bounds();
                if *b <= Decimal::ZERO {
                    return Ok(SetImage::Undefined);
                }
                let lower = (*a > Decimal::ZERO).then_some(a);
                if s.is_zero() {
                    return linear(b, lower, &Decimal::ZERO, down, up);
                }
                (lower.cloned(), b.clone())
            }
            Self::Ball(ball) => {
                let (c, r) = (ball.center(), ball.radius());
                if *c <= -r {
                    return Ok(SetImage::Undefined);
                }
                let lower = (c > r).then_some(c);
                if s.is_zero() {
                    return linear(c, lower, r, down, up);
                }
                if r.is_zero() {
                    (Some(c.clone()), c.clone())
                } else {
                    let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
                    let l = lower.map(|x| work.with_rounding(Rounding::Floor).sub(x, r));
                    (l, work.with_rounding(Rounding::Ceiling).add(c, r))
                }
            }
        };
        // ∂ζ(s,a)/∂a = −s ζ(s+1,a) < 0 for positive s away from the
        // pole. The recurrence at a+1 gives the infinite limit at 0.
        let left = endpoint(s, &hi, down)?;
        let Some(lo) = lo else {
            return Ok(SetImage::Partial(PartialRange::AtLeast(left)));
        };
        let right = endpoint(s, &lo, up)?;
        Ok(SetImage::Defined(Bounds::new(left, right)?))
    }
}
