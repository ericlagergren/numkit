//! Directed real hyperbolic functions on finite decimal intervals.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Interval, Rounding, directed};
use crate::{Ball, Small, Status};

/// Increasing on the positive half-line.
enum Hyperbolic {
    /// (exp(x) − exp(−x))/2.
    Sinh,
    /// (exp(x) + exp(−x))/2 on nonnegative arguments.
    Cosh,
    /// sinh(x)/cosh(x).
    Tanh,
}

impl Hyperbolic {
    /// Reflect odd values before choosing the direction of every operation.
    fn bound(
        &self,
        x: &Decimal,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let negative = !matches!(self, Self::Cosh) && x.is_sign_negative();
        let mode = match (negative, mode) {
            (true, Floor) => Ceiling,
            (true, Ceiling) => Floor,
            _ => mode,
        };
        let y = directed(cx, mode, |c| self.positive(&x.abs(), c))?;
        Ok(if negative { -y } else { y })
    }

    /// Bound one nonnegative argument in the selected direction.
    fn positive(&self, a: &Decimal, cx: &mut Context) -> Decimal {
        let one = Decimal::ONE;
        let leading = match self {
            Self::Sinh | Self::Tanh => a,
            Self::Cosh => &one,
        };
        if a.is_zero() {
            return cx.round(leading);
        }
        if cx.exact {
            return cx.limit();
        }
        let p = cx.precision();
        // Both tanh(a) and 1 - 10^(-p-1) are strictly inside the gap
        // immediately below one. Avoid even a working underflow here.
        if matches!(self, Self::Tanh) && *a >= Decimal::from(2 * (p + 2)) {
            return cx.sub(&one, &Decimal::raw(false, Small(1), -(p as i64) - 1));
        }

        // For 0 < a < 1 the correction to the leading term is below
        // a² in magnitude. Only tanh has a negative correction.
        if a.adjusted() < -(p as i64) - 1 {
            return match (self, cx.rounding) {
                (Self::Tanh, Floor) => cx.fma(&-a, a, a),
                (Self::Tanh, _) | (_, Floor) => cx.round(leading),
                _ => cx.fma(a, a, leading),
            };
        }

        // Allow for cancellation at zero. After the tiny case, the
        // number of extra places fits even on a 32-bit target.
        let extra = a.adjusted().min(0).unsigned_abs() as usize;
        let mut work = Context {
            p: (p + 24 + extra).min(Context::MAX_PRECISION),
            rounding: cx.rounding,
            ..Context::DEFAULT
        };
        let sign = match self {
            Self::Sinh => -Decimal::ONE,
            Self::Cosh => Decimal::ONE,
            Self::Tanh => return Self::tanh_ratio(a, cx, work),
        };
        let u = work.exp_certified(a);
        if !u.is_finite() || work.status().contains(Status::OVERFLOW) {
            cx.raise(work.status());
            return u;
        }

        // Both u - 1/u and u + 1/u increase for u >= 1. Give the
        // reciprocal its sign before rounding, then add in the same
        // direction. Only the final division uses the caller's range.
        let reciprocal = work.div(&sign, &u);
        let twice = work.add(&u, &reciprocal);
        cx.raise(work.status());
        let y = cx.div(&twice, &Decimal::from(2));
        // A downward-rounded difference can lose the tiny positive
        // correction to a. The leading term is always a lower bound.
        if cx.rounding == Floor && y < *leading {
            cx.round(leading)
        } else {
            y
        }
    }

    /// Write tanh(a) as (1 - t)/(1 + t), where t = exp(-a)². For
    /// a lower bound round t and the denominator up, the numerator
    /// and the quotient down. Reverse the choices for an upper bound.
    fn tanh_ratio(a: &Decimal, cx: &mut Context, mut work: Context) -> Decimal {
        work.rounding = match cx.rounding {
            Floor => Ceiling,
            _ => Floor,
        };
        let u = work.exp_certified(&-a);
        if !u.is_finite() {
            cx.raise(work.status());
            return u;
        }
        let t = work.mul(&u, &u);
        let denominator = work.add(&Decimal::ONE, &t);
        work.rounding = cx.rounding;
        let numerator = work.sub(&Decimal::ONE, &t);
        cx.raise(work.status());
        let y = cx.div(&numerator, &denominator);
        if cx.rounding == Ceiling && y > *a {
            cx.round(a)
        } else {
            y
        }
    }
}

mod extended;

impl Interval<Decimal> {
    /// Enclose the hyperbolic sine, preserving the signs of zero endpoints.
    /// Each finite input uses a series bound near zero or a directed
    /// [`Context::exp_certified`] evaluation with guard digits.
    ///
    /// # Errors
    ///
    /// Overflow or exhausted working precision returns [`ConversionError::Range`].
    /// An exact context accepts only zero arguments.
    pub fn sinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            Hyperbolic::Sinh.bound(&self.lo, Floor, cx)?,
            Hyperbolic::Sinh.bound(&self.hi, Ceiling, cx)?,
        )
    }

    /// Enclose the hyperbolic cosine, including its minimum at zero.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(-Decimal::ONE, Decimal::ONE)?;
    /// let y = x.cosh_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::ONE, Decimal::new(15431, 4)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::sinh_with`].
    pub fn cosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let (near, far) = if self.lo.cmp_mag(&self.hi).is_gt() {
            (&self.hi, &self.lo)
        } else {
            (&self.lo, &self.hi)
        };
        let zero = Decimal::ZERO;
        let near = if self.contains_zero() { &zero } else { near };
        Self::new(
            Hyperbolic::Cosh.bound(near, Floor, cx)?,
            Hyperbolic::Cosh.bound(far, Ceiling, cx)?,
        )
    }

    /// Enclose the hyperbolic tangent with finite decimal endpoints.
    /// Preserve signed zeros and use a bound next to ±1 for large inputs.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::singleton(Decimal::from(1000))?;
    /// let y = x.tanh_with(&mut Context::new(4)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::new(9999, 4), Decimal::ONE));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Exhausted working precision returns [`ConversionError::Range`].
    /// An exact context accepts only zero arguments.
    pub fn tanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            Hyperbolic::Tanh.bound(&self.lo, Floor, cx)?,
            Hyperbolic::Tanh.bound(&self.hi, Ceiling, cx)?,
        )
    }
}

impl Ball<Decimal> {
    /// Enclose the hyperbolic sine of the outward-rounded input interval.
    /// The radius includes the rounding error of the new center.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Interval::sinh_with`]. Both input endpoints,
    /// the output center and the radius must fit the context.
    pub fn sinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering [-0, +0] would lose the sign of a negative zero.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.sinh_with(cx)?, cx)
    }

    /// Enclose the hyperbolic cosine, including the minimum at zero.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal};
    /// let x = Ball::new(Decimal::ZERO, Decimal::ONE)?;
    /// let y = x.cosh_with(&mut Context::new(4)?)?;
    /// assert_eq!(y.into_parts(), (Decimal::new(1272, 3), Decimal::new(272, 3)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Interval::cosh_with`]. Both input endpoints,
    /// the output center and the radius must fit the context.
    pub fn cosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.cosh_with(cx)?, cx)
    }

    /// Enclose the hyperbolic tangent. Rounding the center can make a
    /// symmetric enclosure extend beyond ±1.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Interval::tanh_with`]. Both input endpoints,
    /// the output center and the radius must fit the context.
    pub fn tanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        // Recentering [-0, +0] would lose the sign of a negative zero.
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.tanh_with(cx)?, cx)
    }
}
