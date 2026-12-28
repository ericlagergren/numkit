//! Principal polar angles on finite decimal rectangles.

use super::{Bounds, Ceiling, Context, Floor, MAX_DIGITS, cached_half_pi, directed, unit};
use crate::{Ball, ConversionError, Decimal, Interval, Status};

mod extended;

/// Enclose atan(small / large) for 0 < small <= large. The ratio
/// never exceeds one, even after rounding up.
fn acute(small: &Decimal, large: &Decimal, cx: &mut Context) -> Result<Bounds, ConversionError> {
    let lo = directed(cx, Floor, |c| c.div(small, large))?;
    let hi = directed(cx, Ceiling, |c| c.div(small, large))?;
    if hi.is_zero() || hi.adjusted() < -(cx.precision() as i64) {
        // Preserve the correction when squaring the ratio would
        // underflow. Zero is a valid lower bound on an acute angle.
        let lower = if lo.is_zero() {
            Decimal::ZERO
        } else {
            let negative = -&lo;
            directed(cx, Floor, |c| c.fma(&negative, &lo, &lo))?
        };
        return Bounds::new(lower, hi);
    }
    unit(Bounds::new(lo, hi)?, cx)
}

/// One nonzero vector. Reflect across the x-axis only after selecting
/// the quadrant so a negative zero ordinate retains its side of the cut.
fn direction(
    y: &Decimal,
    x: &Decimal,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    let positive = if x.is_zero() {
        cached_half_pi(pi, cx)?.clone()
    } else if y.is_zero() {
        if *x > Decimal::ZERO {
            return Bounds::singleton(y.clone());
        }
        let half = cached_half_pi(pi, cx)?;
        half.add_with(half, cx)?
    } else {
        let a = x.abs();
        let b = y.abs();
        if b > a {
            let correction = acute(&a, &b, cx)?;
            let half = cached_half_pi(pi, cx)?;
            if x.is_sign_negative() {
                half.add_with(&correction, cx)?
            } else {
                half.sub_with(&correction, cx)?
            }
        } else {
            let angle = acute(&b, &a, cx)?;
            if x.is_sign_negative() {
                let half = cached_half_pi(pi, cx)?;
                half.add_with(half, cx)?.sub_with(&angle, cx)?
            } else {
                angle
            }
        }
    };
    if y.is_sign_negative() {
        positive.try_neg()
    } else {
        Ok(positive)
    }
}

/// Retain both limiting angles at a branch jump.
fn full_cut(cx: &mut Context) -> Result<Bounds, ConversionError> {
    let half = super::half_pi(cx)?;
    let end = half.add_with(&half, cx)?.hi;
    Bounds::new(-&end, end)
}

/// Share the precision limit, work flags and final directed rounding.
fn evaluate(
    cx: &mut Context,
    image: impl FnOnce(&mut Context) -> Result<Bounds, ConversionError>,
) -> Result<Bounds, ConversionError> {
    if cx.exact || cx.precision() > MAX_DIGITS {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Err(ConversionError::Range);
    }
    let mut work = Context {
        p: cx.precision() + 16,
        ..Context::DEFAULT
    };
    let result = image(&mut work);
    cx.raise(work.status());
    result?.round_with(cx)
}

/// A cut crossing reaches both limiting angles. Elsewhere the two
/// partial derivatives have constant signs along each rectangle edge.
fn rectangle(y: &Bounds, x: &Bounds, cx: &mut Context) -> Result<Bounds, ConversionError> {
    if x.hi < Decimal::ZERO && y.lo.is_sign_negative() != y.hi.is_sign_negative() {
        return full_cut(cx);
    }
    let mut pi = None;
    let mut hull = direction(&y.lo, &x.lo, &mut pi, cx)?;
    if !x.is_singleton() || !y.is_singleton() {
        for (a, b) in [(&y.lo, &x.hi), (&y.hi, &x.lo), (&y.hi, &x.hi)] {
            hull = hull.hull(direction(a, b, &mut pi, cx)?);
        }
    }
    Ok(hull)
}

impl Interval<Decimal> {
    /// Enclose the principal polar angles of all `(x, self)` in radians.
    /// On the negative x-axis, the sign of zero selects +π or −π.
    /// A rectangle meeting both sides of the cut gives the outward hull
    /// of `[-π, π]`. Zero angles retain their signs on the positive axis.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let y = Interval::singleton(-Decimal::ZERO)?;
    /// let x = Interval::singleton(-Decimal::ONE)?;
    /// let a = y.atan2_with(&x, &mut Context::new(5)?)?;
    /// assert_eq!(a.into_bounds(), (Decimal::new(-31416, 4), Decimal::new(-31415, 4)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] if the rectangle contains
    /// the origin. Nonzero angles have the work limits of
    /// [`Interval::atan_with`].
    pub fn atan2_with(&self, x: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.contains_zero() && x.contains_zero() {
            return Err(ConversionError::Invalid);
        }
        if self.lo.is_zero() && self.hi.is_zero() && x.lo > Decimal::ZERO {
            return self.round_with(cx);
        }
        evaluate(cx, |work| rectangle(self, x, work))
    }
}

impl Ball<Decimal> {
    /// Enclose the principal angles over the outward coordinate intervals.
    /// When the ordinate ball touches zero, its center's sign selects
    /// the branch there, including for a point at signed zero.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::atan2_with`] and ball conversion errors.
    /// The outward rectangle must exclude the origin.
    pub fn atan2_with(&self, x: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        let x = x.interval_with(cx)?;
        if self.is_singleton() && self.center().is_zero() && x.lo > Decimal::ZERO {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        let mut y = self.interval_with(cx)?;
        // Rounding center − radius down can introduce a negative zero
        // at exact tangency, and rounding center + radius up a positive one.
        if &self.center().abs() == self.radius() {
            if self.center().is_sign_negative() && y.hi.is_zero() {
                y.hi = -y.hi.abs();
            }
            if !self.center().is_sign_negative() && y.lo.is_zero() {
                y.lo = y.lo.abs();
            }
        }
        Self::from_interval_with(y.atan2_with(&x, cx)?, cx)
    }
}
