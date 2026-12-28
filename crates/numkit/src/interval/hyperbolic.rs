//! Directed real hyperbolic functions on finite decimal intervals.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Interval, Rounding, directed};
use crate::{MAX_PRECISION, Status};

/// Increasing on the positive half-line.
enum Hyperbolic {
    /// (exp(x) − exp(−x))/2.
    Sinh,
    /// (exp(x) + exp(−x))/2 on nonnegative arguments.
    Cosh,
}

impl Hyperbolic {
    /// Reflect odd values before choosing the direction of every operation.
    fn bound(
        &self,
        x: &Decimal,
        mode: Rounding,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let negative = matches!(self, Self::Sinh) && x.is_sign_negative();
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
            Self::Sinh => a,
            Self::Cosh => &one,
        };
        if a.is_zero() {
            return cx.round(leading);
        }
        if cx.exact {
            return cx.limit();
        }
        // For 0 < a < 1 both series tails after the leading term
        // are positive and below a². Fuse the correction so it cannot
        // disappear before the final outward rounding.
        if a.adjusted() < -(cx.precision() as i64) - 1 {
            return if cx.rounding == Floor {
                cx.round(leading)
            } else {
                cx.fma(a, a, leading)
            };
        }

        // Allow for cancellation at zero. After the tiny case, the
        // number of extra places fits even on a 32-bit target.
        let extra = a.adjusted().min(0).unsigned_abs() as usize;
        let mut work = Context {
            p: (cx.precision() + 24 + extra).min(MAX_PRECISION),
            rounding: cx.rounding,
            ..Context::DEFAULT
        };
        let u = work.exp_certified(a);
        if !u.is_finite() || work.status().contains(Status::OVERFLOW) {
            cx.raise(work.status());
            return u;
        }

        // Both u - 1/u and u + 1/u increase for u >= 1. Give the
        // reciprocal its sign before rounding, then add in the same
        // direction. Only the final division uses the caller's range.
        let sign = match self {
            Self::Sinh => -Decimal::ONE,
            Self::Cosh => Decimal::ONE,
        };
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
}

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
}
