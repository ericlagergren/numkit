//! Inverse hyperbolic functions of lazy points and measured sets.

#[cfg(feature = "real")]
use crate::{
    Ball,
    real::{PartialRange, RealSet, SetImage},
};
use crate::{
    FloatContext,
    real::{Bounds, Real, RealEndpoint, RealError, adaptive::Meter, series},
};

impl<T: RealEndpoint> Real<T> {
    /// Inverse hyperbolic sine on the real line. Large magnitudes use
    /// logarithms after a reciprocal, avoiding the square of the input.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let x = DecimalReal::from(3) / DecimalReal::from(4);
    /// assert_eq!(x.asinh().enclose(5)?.to_string(), "[0.69314, 0.69315]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn asinh(self) -> Self {
        self.unary(crate::real::UnaryOp::Asinh)
    }

    /// Inverse hyperbolic cosine on [1, +∞). A point enclosure straddling
    /// one needs refinement, even if the exact answer is zero.
    pub fn acosh(self) -> Self {
        self.unary(crate::real::UnaryOp::Acosh)
    }

    /// Inverse hyperbolic tangent strictly between −1 and 1. Refinement
    /// must exclude both poles. A point proven to be at or beyond either
    /// pole gives [RealError::Domain].
    pub fn atanh(self) -> Self {
        self.unary(crate::real::UnaryOp::Atanh)
    }
}

/// Shared by the lazy inverse hyperbolic sine and cosine.
pub(in crate::real) fn asinh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(asinh_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn asinh_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    Odd::Asinh.enclose(x, cx, meter).await
}

/// Increasing odd functions. Every series uses the point evaluator's meter.
enum Odd {
    /// Inverse hyperbolic sine.
    Asinh,
    /// Inverse hyperbolic tangent within its domain.
    Atanh,
}

impl Odd {
    /// Evaluate each distinct endpoint once. Preserve both signs of zero.
    async fn enclose<T: RealEndpoint>(
        &self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        let (lo, hi) = x.as_bounds();
        if x.is_singleton() && lo.is_zero() {
            return Ok(x.clone());
        }
        let left = self.endpoint(lo, cx, meter).await?;
        if x.is_singleton() {
            return Ok(left);
        }
        Ok(left.hull(self.endpoint(hi, cx, meter).await?))
    }

    /// Reduce the magnitude to a small atanh series or metered logarithms.
    async fn endpoint<T: RealEndpoint>(
        &self,
        x: &T,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        if x.is_zero() {
            return Ok(Bounds::singleton(x.clone())?);
        }
        let t = Bounds::singleton(x.try_abs()?)?;
        let one = Bounds::singleton(T::ONE)?;
        let y = match self {
            Self::Asinh if *t.as_bounds().0 <= T::ONE => {
                // tanh(asinh(t)/2) = t/(1 + sqrt(1+t²)) <= 1/2.
                let root = one.add_with(&t.square_with(cx)?, cx)?.sqrt_with(cx)?;
                let z = t.div_with(&one.add_with(&root, cx)?, cx)?;
                let half = series::odd_series_kernel(&z, false, cx, meter).await?;
                half.add_with(&half, cx)?
            }
            Self::Asinh => {
                let r = one.div_with(&t, cx)?;
                let root = one.add_with(&r.square_with(cx)?, cx)?.sqrt_with(cx)?;
                let correction = series::ln_kernel(&one.add_with(&root, cx)?, cx, meter).await?;
                series::ln_kernel(&t, cx, meter)
                    .await?
                    .add_with(&correction, cx)?
            }
            Self::Atanh if *t.as_bounds().0 <= T::from(0.5) => {
                series::odd_series_kernel(&t, false, cx, meter).await?
            }
            Self::Atanh => {
                let numerator = one.add_with(&t, cx)?;
                let ratio = numerator.div_with(&one.sub_with(&t, cx)?, cx)?;
                let log = series::ln_kernel(&ratio, cx, meter).await?;
                log.div_with(&Bounds::singleton(T::from(2))?, cx)?
            }
        };
        if x.is_sign_negative() {
            Ok(y.try_neg()?)
        } else {
            Ok(y)
        }
    }
}

/// Inverse hyperbolic cosine on a range at or above one.
pub(in crate::real) fn acosh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(acosh_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn acosh_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if *hi < T::ONE {
        return Err(RealError::Domain);
    }
    if *lo < T::ONE {
        return Err(RealError::Unresolved);
    }
    if *hi == T::ONE {
        return Ok(Bounds::singleton(T::ZERO)?);
    }
    // acosh(x) = 2 asinh(sqrt((x - 1)/2)).
    let gap = x.sub_with(&Bounds::singleton(T::ONE)?, cx)?;
    let half = gap.div_with(&Bounds::singleton(T::from(2))?, cx)?;
    let y = asinh_kernel(&half.sqrt_with(cx)?, cx, meter).await?;
    Ok(y.add_with(&y, cx)?)
}

/// Inverse hyperbolic tangent on a range inside (−1, 1).
pub(in crate::real) fn atanh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(atanh_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn atanh_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if *hi <= -T::ONE || *lo >= T::ONE {
        return Err(RealError::Domain);
    }
    if *lo <= -T::ONE || *hi >= T::ONE {
        return Err(RealError::Unresolved);
    }
    Odd::Atanh.enclose(x, cx, meter).await
}
#[cfg(feature = "real")]
impl<T: RealEndpoint> RealSet<T> {
    /// Enclose the inverse hyperbolic sine of a measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, exhausted working precision or arithmetic errors.
    pub fn asinh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        Ok(SetImage::Defined(T::monotone(
            &x,
            &mut cx,
            Bounds::asinh_with,
            asinh,
        )?))
    }

    /// Enclose the inverse hyperbolic cosine on the part at or above one.
    /// The closed domain includes a single point of contact at one.
    ///
    /// # Errors
    ///
    /// Same limits as [Self::asinh_at].
    pub fn acosh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        // A rounded upper endpoint equal to one would not prove that
        // the exact measurement reaches one. Decide that first.
        let (x, full) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let (lo, hi) = x.as_bounds();
                if *hi < T::ONE {
                    return Ok(SetImage::Undefined);
                }
                // A discarded lower endpoint can exceed the context range.
                let full = *lo >= T::ONE;
                let valid = if full {
                    x.clone()
                } else {
                    Bounds::new(T::ONE, hi.clone())?
                };
                (valid.round_with(&mut cx)?, full)
            }
            Self::Ball(b) if *b.center() < T::ONE => {
                if !b.contains(&T::ONE) {
                    return Ok(SetImage::Undefined);
                }
                // The entire lower half is invalid. Avoid forming its
                // possibly overflowing endpoint.
                let c = Bounds::singleton(b.center().clone())?;
                let r = Bounds::singleton(b.radius().clone())?;
                let upper = c.add_with(&r, &mut cx)?.into_bounds().1;
                (Bounds::new(T::ONE, upper)?, false)
            }
            Self::Ball(b) => {
                // One is exactly representable even at one digit. Rounding
                // the lower bound down preserves the test for full coverage.
                let (lo, hi) = b.interval_with(&mut cx)?.into_bounds();
                let full = lo >= T::ONE;
                let lower = if full { lo } else { T::ONE };
                (Bounds::new(lower, hi)?, full)
            }
        };
        let image = T::monotone(&x, &mut cx, Bounds::acosh_with, acosh)?;
        Ok(if full {
            SetImage::Defined(image)
        } else {
            SetImage::Partial(PartialRange::Bounded(image))
        })
    }

    /// Enclose the inverse hyperbolic tangent on the part strictly
    /// between −1 and 1. Approaching a pole gives an unbounded end.
    ///
    /// # Errors
    ///
    /// Returns [RealError::Unresolved] if rounding alone introduced a
    /// pole. Retry the original measurement at higher precision. Other
    /// limits are those of [Self::asinh_at].
    pub fn atanh_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        // Select the intersection with the closed unit interval before
        // rounding. This avoids overflow on discarded ball endpoints.
        let (valid, left, right) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let unit = Bounds::new(-T::ONE, T::ONE)?;
                let clipped = unit.intersection(x.clone());
                let y = clipped.map(|b| b.round_with(&mut cx)).transpose()?;
                (y, x.contains(-T::ONE), x.contains(T::ONE))
            }
            Self::Ball(x) => {
                let unit = Ball::new(T::ZERO, T::ONE)?;
                let y = unit.intersection_with(x, &mut cx)?;
                (y, x.contains(&-T::ONE), x.contains(&T::ONE))
            }
        };
        let Some(x) = valid else {
            return Ok(SetImage::Undefined);
        };
        let (lo, hi) = x.as_bounds();
        if *hi <= -T::ONE || *lo >= T::ONE {
            return Ok(SetImage::Undefined);
        }
        if (!left && *lo <= -T::ONE) || (!right && *hi >= T::ONE) {
            return Err(RealError::Unresolved);
        }

        let range = match (left, right) {
            (false, false) => {
                return Ok(SetImage::Defined(T::monotone(
                    &x,
                    &mut cx,
                    Bounds::atanh_with,
                    atanh,
                )?));
            }
            (true, true) => PartialRange::Entire,
            (true, false) => {
                let y = T::monotone(
                    &Bounds::singleton(hi.clone())?,
                    &mut cx,
                    Bounds::atanh_with,
                    atanh,
                )?;
                PartialRange::AtMost(y.into_bounds().1)
            }
            (false, true) => {
                let y = T::monotone(
                    &Bounds::singleton(lo.clone())?,
                    &mut cx,
                    Bounds::atanh_with,
                    atanh,
                )?;
                PartialRange::AtLeast(y.into_bounds().0)
            }
        };
        Ok(SetImage::Partial(range))
    }
}
