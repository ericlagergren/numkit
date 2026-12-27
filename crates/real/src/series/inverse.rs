//! Principal inverse circular functions in radians.

use numkit::{Context, Decimal};

use super::{HALF, odd_series, pi, point};
use crate::{Bounds, RealError, adaptive::Meter};

#[derive(Clone, Copy)]
pub(crate) enum Inverse {
    Atan,
    Asin,
    Acos,
}

impl Inverse {
    /// Each function is monotone on its domain. Point evaluation must
    /// establish domain inclusion, even when only one end is uncertain.
    pub(crate) fn enclose(
        self,
        x: &Bounds,
        cx: &mut Context,
        meter: &mut Meter,
    ) -> Result<Bounds, RealError> {
        let (lo, hi) = x.as_bounds();
        if !matches!(self, Self::Atan) {
            if *lo > Decimal::ONE || *hi < -Decimal::ONE {
                return Err(RealError::Domain);
            }
            if *lo < -Decimal::ONE || *hi > Decimal::ONE {
                return Err(RealError::Unresolved);
            }
        }
        // Keep both signs of an ambiguous zero for odd functions.
        if x.is_singleton() && lo.is_zero() && !matches!(self, Self::Acos) {
            return Ok(x.clone());
        }
        let left = self.endpoint(lo, cx, meter)?;
        if x.is_singleton() {
            return Ok(left);
        }
        Ok(left.hull(self.endpoint(hi, cx, meter)?))
    }

    fn endpoint(
        self,
        x: &Decimal,
        cx: &mut Context,
        meter: &mut Meter,
    ) -> Result<Bounds, RealError> {
        if x.is_zero() {
            return if matches!(self, Self::Acos) {
                Ok(pi(cx, meter)?.div_with(&point(2)?, cx)?)
            } else {
                Ok(Bounds::singleton(x.clone())?)
            };
        }
        let negative = x.is_sign_negative();
        let t = Bounds::singleton(x.abs())?;
        let one = point(1)?;
        let two = point(2)?;
        let mut angle = match self {
            // Take the reciprocal before squaring a large argument.
            Self::Atan if t.as_bounds().0 > &Decimal::ONE => {
                let small = atan_unit(&one.div_with(&t, cx)?, cx, meter)?;
                pi(cx, meter)?.div_with(&two, cx)?.sub_with(&small, cx)?
            }
            Self::Atan => atan_unit(&t, cx, meter)?,
            // For 0 <= t <= 1 use the tangent of half the desired angle.
            // Factor 1-t² before taking the root. Neither denominator can
            // vanish and acos keeps relative accuracy near t = 1.
            Self::Asin => {
                let square = one.sub_with(&t, cx)?.mul_with(&one.add_with(&t, cx)?, cx)?;
                let denominator = one.add_with(&square.sqrt_with(cx)?, cx)?;
                let half = atan_unit(&t.div_with(&denominator, cx)?, cx, meter)?;
                half.mul_with(&two, cx)?
            }
            Self::Acos => {
                let ratio = one.sub_with(&t, cx)?.div_with(&one.add_with(&t, cx)?, cx)?;
                let half = atan_unit(&ratio.sqrt_with(cx)?, cx, meter)?;
                let acute = half.mul_with(&two, cx)?;
                if negative {
                    pi(cx, meter)?.sub_with(&acute, cx)?
                } else {
                    acute
                }
            }
        };
        // A coarse outward subtraction involving π may cross zero.
        if angle.as_bounds().0 < &Decimal::ZERO {
            angle = Bounds::new(Decimal::ZERO, angle.into_bounds().1)?;
        }
        if negative && !matches!(self, Self::Acos) {
            angle = angle.try_neg()?;
        }
        Ok(angle)
    }
}

/// Enclose atan(t) on 0 <= t <= 1. A single half-angle step
/// t / (1 + sqrt(1 + t²)) reduces the upper bound to at most 1/2.
/// Both 1 and 2 remain exactly representable at every precision.
fn atan_unit(t: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    if t.is_singleton() {
        if t.contains_zero() {
            return point(0);
        }
        if *t.as_bounds().0 == Decimal::ONE {
            return Ok(pi(cx, meter)?.div_with(&point(4)?, cx)?);
        }
    }
    if t.as_bounds().1 <= &HALF {
        return odd_series(t, true, cx, meter);
    }
    let one = point(1)?;
    let root = one.add_with(&t.square_with(cx)?, cx)?.sqrt_with(cx)?;
    let half = t.div_with(&one.add_with(&root, cx)?, cx)?;
    Ok(odd_series(&half, true, cx, meter)?.mul_with(&point(2)?, cx)?)
}
