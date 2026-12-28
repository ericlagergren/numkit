//! Inverse sine and cosine through a bounded half-angle tangent.

use super::{
    Bounds, Ceiling, Context, Floor, MAX_DIGITS, Rounding, cached_half_pi, directed, unit,
};
use crate::{Ball, ConversionError, Decimal, Decoration, ExtendedInterval, Interval, Status};

/// Which principal angle to enclose.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Inverse {
    /// Increasing from −π/2 to π/2.
    Sine,
    /// Decreasing from π to zero.
    Cosine,
}

impl Inverse {
    /// Enclose the angle after handling exact zero results.
    fn angle(
        self,
        x: &Decimal,
        pi: &mut Option<Bounds>,
        cx: &mut Context,
    ) -> Result<Bounds, ConversionError> {
        let t = x.abs();
        if t.is_zero() || t == Decimal::ONE {
            let half = cached_half_pi(pi, cx)?;
            return match (self, x.is_sign_negative()) {
                (Self::Sine, true) => half.clone().try_neg(),
                (Self::Cosine, true) if !t.is_zero() => half.add_with(half, cx),
                _ => Ok(half.clone()),
            };
        }

        // Form 1 − t directly from the exact input. Rounding t to one
        // first could erase the entire angle for acos just below one.
        let a = Bounds::singleton(t)?;
        let one = Bounds::singleton(Decimal::ONE)?;
        let minus = one.sub_with(&a, cx)?;
        let plus = one.add_with(&a, cx)?;
        let tangent = match self {
            Self::Sine => {
                let root = minus.mul_with(&plus, cx)?.sqrt_with(cx)?;
                a.div_with(&one.add_with(&root, cx)?, cx)?
            }
            Self::Cosine => minus.div_with(&plus, cx)?.sqrt_with(cx)?,
        };
        let half = unit(tangent, cx)?;
        let positive = half.add_with(&half, cx)?;
        if !x.is_sign_negative() {
            return Ok(positive);
        }
        match self {
            Self::Sine => positive.try_neg(),
            Self::Cosine => {
                let half = cached_half_pi(pi, cx)?;
                half.add_with(half, cx)?.sub_with(&positive, cx)
            }
        }
    }

    /// Preserve signs and corrections before final directed rounding.
    fn endpoint(
        self,
        x: &Decimal,
        mode: Rounding,
        pi: &mut Option<Bounds>,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        if self == Self::Sine && x.is_zero() {
            return directed(cx, mode, |c| c.round(x));
        }
        if self == Self::Cosine && *x == Decimal::ONE {
            return directed(cx, mode, |c| c.round(&Decimal::ZERO));
        }
        if cx.exact || cx.precision() > MAX_DIGITS {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        }
        if self == Self::Sine && x.adjusted() < -(cx.precision() as i64) - 1 {
            // For tiny t = |x|, t <= asin(t) <= t + t².
            return directed(cx, mode, |c| match (x.is_sign_negative(), mode) {
                (false, Ceiling) => c.fma(x, x, x),
                (true, Floor) => c.fma(&-x, x, x),
                _ => c.round(x),
            });
        }
        let mut work = Context {
            p: cx.precision() + 16,
            ..Context::DEFAULT
        };
        let result = self.angle(x, pi, &mut work);
        cx.raise(work.status());
        let bounds = result?;
        let y = if mode == Floor { bounds.lo } else { bounds.hi };
        directed(cx, mode, |c| c.round(&y))
    }

    /// Evaluate the extrema only after checking the whole domain.
    fn image(
        self,
        lo: &Decimal,
        hi: &Decimal,
        cx: &mut Context,
    ) -> Result<Bounds, ConversionError> {
        if *lo < -Decimal::ONE || *hi > Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        let (a, b) = match self {
            Self::Sine => (lo, hi),
            Self::Cosine => (hi, lo),
        };
        let mut pi = None;
        let lower = self.endpoint(a, Floor, &mut pi, cx)?;
        let upper = self.endpoint(b, Ceiling, &mut pi, cx)?;
        Bounds::new(lower, upper)
    }

    /// Intersect exact endpoints with the domain before any arithmetic.
    fn extended(
        self,
        x: &ExtendedInterval<Decimal>,
        cx: &mut Context,
    ) -> Result<ExtendedInterval<Decimal>, ConversionError> {
        let Some((lo, hi)) = x.as_bounds() else {
            return Ok(x.clone());
        };
        let minus = -Decimal::ONE;
        let plus = Decimal::ONE;
        let lo = lo.filter(|v| **v >= minus);
        let hi = hi.filter(|v| **v <= plus);
        let decoration = if lo.is_none() || hi.is_none() {
            Decoration::Trv
        } else {
            x.decoration()
        };
        let a = lo.unwrap_or(&minus);
        let b = hi.unwrap_or(&plus);
        if a > b {
            return Ok(ExtendedInterval::empty());
        }
        Ok(ExtendedInterval::from(self.image(a, b, cx)?).weaken(decoration))
    }
}

impl Interval<Decimal> {
    /// Enclose principal inverse sine in radians. Both signs of zero are exact.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::singleton(Decimal::new(5, 1))?;
    /// let y = x.asin_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::new(52359, 5), Decimal::new(52360, 5)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects input outside `[-1, 1]` with [`ConversionError::Invalid`].
    /// Nonzero angles have the work limits of [`Interval::atan_with`].
    pub fn asin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Inverse::Sine.image(&self.lo, &self.hi, cx)
    }

    /// Enclose principal inverse cosine in radians. The right endpoint
    /// gives the lower bound. The angle at one is exactly positive zero.
    ///
    /// # Errors
    ///
    /// Rejects input outside `[-1, 1]` with [`ConversionError::Invalid`].
    /// Nonzero angles have the work limits of [`Interval::atan_with`].
    pub fn acos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Inverse::Cosine.image(&self.lo, &self.hi, cx)
    }
}

impl ExtendedInterval<Decimal> {
    /// Enclose inverse sine on the intersection with `[-1, 1]`.
    /// Clipping weakens the decoration to [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::asin_with`] errors on the retained domain.
    pub fn asin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Inverse::Sine.extended(self, cx)
    }

    /// Enclose inverse cosine on the intersection with `[-1, 1]`.
    /// Clipping weakens the decoration to [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::acos_with`] errors on the retained domain.
    pub fn acos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Inverse::Cosine.extended(self, cx)
    }
}

impl Ball<Decimal> {
    /// Enclose inverse sine over the outward interval. A point at zero
    /// retains the sign of its center.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::asin_with`] and ball conversion errors.
    pub fn asin_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_singleton() && self.center().is_zero() {
            return Self::new(cx.round(self.center()), cx.round(&Decimal::ZERO));
        }
        Self::from_interval_with(self.interval_with(cx)?.asin_with(cx)?, cx)
    }

    /// Enclose inverse cosine over the outward interval.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::acos_with`] and ball conversion errors.
    pub fn acos_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.acos_with(cx)?, cx)
    }
}
