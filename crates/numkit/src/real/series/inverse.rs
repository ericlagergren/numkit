//! Principal inverse circular functions in radians.

use super::{odd_series_kernel, pi_kernel, point};
use crate::real::{Bounds, RealEndpoint, RealError, adaptive::Meter};

/// The inverse circular functions.
#[derive(Clone, Copy)]
pub(crate) enum Inverse {
    /// Inverse tangent.
    Atan,
    /// Inverse sine.
    Asin,
    /// Inverse cosine.
    Acos,
}

impl Inverse {
    /// Each function is monotone on its domain. Point evaluation must
    /// establish domain inclusion, even when only one end is uncertain.
    pub(crate) fn enclose<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Bounds<T>, RealError> {
        crate::real::adaptive::run!(self.enclose_kernel(x, cx, meter))
    }

    /// Point-pass continuation for the same kernel.
    pub(crate) async fn enclose_kernel<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        let (lo, hi) = x.as_bounds();
        if !matches!(self, Self::Atan) {
            if *lo > T::ONE || *hi < -T::ONE {
                return Err(RealError::Domain);
            }
            if *lo < -T::ONE || *hi > T::ONE {
                return Err(RealError::Unresolved);
            }
        }
        // Keep both signs of an ambiguous zero for odd functions.
        if x.is_singleton() && lo.is_zero() && !matches!(self, Self::Acos) {
            return Ok(x.clone());
        }
        let mut hull: Option<Bounds<T>> = None;
        let count = if x.is_singleton() { 1 } else { 2 };
        for endpoint in [lo, hi].into_iter().take(count) {
            let next = self.endpoint(endpoint, cx, meter).await?;
            hull = Some(match hull {
                None => next,
                Some(previous) => previous.hull(next),
            });
        }
        hull.ok_or(RealError::Unresolved)
    }

    /// Evaluate at one point in the domain.
    async fn endpoint<T: RealEndpoint>(
        self,
        x: &T,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        if x.is_zero() {
            return if matches!(self, Self::Acos) {
                Ok(pi_kernel(cx, meter).await?.div_with(&point(2)?, cx)?)
            } else {
                Ok(Bounds::singleton(x.clone())?)
            };
        }
        let negative = x.is_sign_negative();
        let (argument, reciprocal) = self.atan_argument(x, cx)?;
        let acute = atan_unit(&argument, cx, meter).await?;
        let mut angle = if matches!(self, Self::Atan) {
            acute
        } else {
            acute.mul_with(&point(2)?, cx)?
        };
        if reciprocal || (matches!(self, Self::Acos) && negative) {
            let pi = pi_kernel(cx, meter).await?;
            let total = if reciprocal {
                pi.div_with(&point(2)?, cx)?
            } else {
                pi
            };
            angle = total.sub_with(&angle, cx)?;
        }
        // A coarse outward subtraction involving π may cross zero.
        if angle.as_bounds().0 < &T::ZERO {
            angle = Bounds::new(T::ZERO, angle.into_bounds().1)?;
        }
        if negative && !matches!(self, Self::Acos) {
            angle = angle.try_neg()?;
        }
        Ok(angle)
    }

    /// Reduce the magnitude to a tangent in [0, 1].
    fn atan_argument<T: RealEndpoint>(
        self,
        x: &T,
        cx: &mut T::Context,
    ) -> Result<(Bounds<T>, bool), RealError> {
        let t = Bounds::singleton(x.try_abs()?)?;
        let one = point(1)?;
        let reciprocal = matches!(self, Self::Atan) && t.as_bounds().0 > &T::ONE;
        let argument = match self {
            // Take the reciprocal before squaring a large argument.
            Self::Atan if reciprocal => one.div_with(&t, cx)?,
            Self::Atan => t,
            // For 0 <= t <= 1 use the tangent of half the desired angle.
            // Factor 1-t² before taking the root. Neither denominator can
            // vanish and acos keeps relative accuracy near t = 1.
            Self::Asin => {
                let square = one.sub_with(&t, cx)?.mul_with(&one.add_with(&t, cx)?, cx)?;
                let denominator = one.add_with(&square.sqrt_with(cx)?, cx)?;
                t.div_with(&denominator, cx)?
            }
            Self::Acos => {
                let ratio = one.sub_with(&t, cx)?.div_with(&one.add_with(&t, cx)?, cx)?;
                ratio.sqrt_with(cx)?
            }
        };
        Ok((argument, reciprocal))
    }
}

/// Enclose atan(t) on 0 <= t <= 1. A single half-angle step
/// t / (1 + sqrt(1 + t²)) reduces the upper bound to at most 1/2.
/// Both 1 and 2 remain exactly representable at every precision.
async fn atan_unit<T: RealEndpoint>(
    t: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    if t.is_singleton() {
        if t.contains_zero() {
            return point(0);
        }
        if *t.as_bounds().0 == T::ONE {
            return Ok(pi_kernel(cx, meter).await?.div_with(&point(4)?, cx)?);
        }
    }
    let half;
    let halve = t.as_bounds().1 > &T::from(0.5);
    let argument = if halve {
        half = atan_half(t, cx)?;
        &half
    } else {
        t
    };
    let angle = odd_series_kernel(argument, true, cx, meter).await?;
    if halve {
        Ok(angle.mul_with(&point(2)?, cx)?)
    } else {
        Ok(angle)
    }
}

/// Tangent of half the angle associated with the original tangent.
fn atan_half<T: RealEndpoint>(t: &Bounds<T>, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    let one = point(1)?;
    let root = one.add_with(&t.square_with(cx)?, cx)?.sqrt_with(cx)?;
    Ok(t.div_with(&one.add_with(&root, cx)?, cx)?)
}

/// Principal polar angle over a rectangle with at least one nonzero
/// point. The caller decides domain coverage before invoking the kernel.
pub(crate) fn polar<T: RealEndpoint>(
    y: &Bounds<T>,
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(polar_kernel(y, x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(crate) async fn polar_kernel<T: RealEndpoint>(
    y: &Bounds<T>,
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (yl, yh) = y.as_bounds();
    let (xl, xh) = x.as_bounds();
    if *xl < T::ZERO && yl.is_sign_negative() != yh.is_sign_negative() {
        // Both sides of the branch cut, including opposite signed zeros.
        let upper = pi_kernel(cx, meter).await?.into_bounds().1;
        return Ok(Bounds::new(-upper.clone(), upper)?);
    }
    // Off the cut the angle is monotone on each edge. If the origin
    // is a vertex, the other three corners include both axis directions.
    let mut hull: Option<Bounds<T>> = None;
    let ny = if y.is_singleton() && yl.is_sign_negative() == yh.is_sign_negative() {
        1
    } else {
        2
    };
    let nx = if x.is_singleton() { 1 } else { 2 };
    for v in [yl, yh].into_iter().take(ny) {
        for u in [xl, xh].into_iter().take(nx) {
            if v.is_zero() && u.is_zero() {
                continue;
            }
            let angle = corner(v, u, cx, meter).await?;
            hull = Some(match hull {
                None => angle,
                Some(existing) => existing.hull(angle),
            });
        }
    }
    hull.ok_or(RealError::Domain)
}

/// The angle of the point (x, y), which is not the origin.
async fn corner<T: RealEndpoint>(
    y: &T,
    x: &T,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    // Divide the smaller magnitude by the larger one. In particular
    // a tiny x near the vertical axis never produces a huge tangent.
    let angle = if y.is_zero() {
        if !x.is_sign_negative() {
            return Ok(Bounds::singleton(y.clone())?);
        }
        pi_kernel(cx, meter).await?
    } else if x.is_zero() {
        pi_kernel(cx, meter).await?.div_with(&point(2)?, cx)?
    } else {
        let vertical = y.total_cmp_abs(x).is_gt();
        let (a, b) = if vertical { (x, y) } else { (y, x) };
        let ratio =
            Bounds::singleton(a.try_abs()?)?.div_with(&Bounds::singleton(b.try_abs()?)?, cx)?;
        let acute = atan_unit(&ratio, cx, meter).await?;
        if vertical {
            let half = pi_kernel(cx, meter).await?.div_with(&point(2)?, cx)?;
            if x.is_sign_negative() {
                half.add_with(&acute, cx)?
            } else {
                half.sub_with(&acute, cx)?
            }
        } else if x.is_sign_negative() {
            pi_kernel(cx, meter).await?.sub_with(&acute, cx)?
        } else {
            acute
        }
    };
    if y.is_sign_negative() {
        Ok(angle.try_neg()?)
    } else {
        Ok(angle)
    }
}
