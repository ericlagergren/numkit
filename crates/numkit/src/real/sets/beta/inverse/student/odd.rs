//! For ν = 2m + 1 invert in s = |t|/√ν. Multiply the residual
//! by π C_m so its derivative is exactly (1+s²)^(−m−1).

use super::{Endpoint, HALF, direction, point};
use crate::{
    Context, Decimal,
    real::{
        Bounds, Limits, RealError,
        adaptive::Meter,
        series,
        sets::beta::{
            coordinates,
            inverse::midpoint,
            student::{cosine_factor, odd},
        },
    },
};

/// Largest absolute deviation solved from central mass.
const CENTER: Decimal = Decimal::new(125, 3);
/// Cauchy tail probability at one.
const QUARTER: Decimal = Decimal::new(25, 2);

/// Integral normalization and target for a fixed probability.
struct Target {
    /// Half the even part of the degree count.
    m: u32,
    /// Enclosure of π.
    pi: Bounds,
    /// Scaled mass between zero and the quantile.
    center: Bounds,
    /// Scaled outer mass for reciprocal coordinates.
    tail: Option<Bounds>,
}

impl Target {
    /// At s ≤ 1 use the area from zero. For s > 1 subtract the
    /// reciprocal tail directly from the requested small probability.
    fn residual(&self, s: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        if *s.as_bounds().1 <= Decimal::ONE {
            let mut limits = Limits::new(cx.precision());
            limits.max_terms = 4 * cx.precision() + 9;
            let area = odd::central(s.clone(), self.m, &self.pi, cx, &mut Meter::new(limits))?;
            Ok(area.sub_with(&self.center, cx)?)
        } else {
            let q = self.tail.as_ref().ok_or(RealError::Unresolved)?;
            let r = point(1)?.div_with(s, cx)?;
            Ok(q.sub_with(&odd::tail(r, self.m, cx)?, cx)?)
        }
    }

    /// The reciprocal derivative on the entire bracket. Exponentiation
    /// by squaring takes at most six steps for m ≤ 31.
    fn reciprocal(&self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let mut power = point(1)?.add_with(&x.square_with(cx)?, cx)?;
        let mut y = point(1)?;
        let mut n = self.m + 1;
        while n > 0 {
            if n % 2 == 1 {
                y = y.mul_with(&power, cx)?;
            }
            n /= 2;
            if n != 0 {
                power = power.square_with(cx)?;
            }
        }
        Ok(y)
    }

    /// For any root r in X and midpoint v the mean value theorem
    /// gives r = v − f(v)/f'(ξ) with ξ in X. This intersection also
    /// discards a half whenever the sign at v is known.
    fn solve(&self, hi: Decimal, p: usize, cx: &mut Context) -> Result<Bounds, RealError> {
        let mut x = Bounds::new(Decimal::ZERO, hi)?;
        for _ in 0..4 * (p + 16) {
            let (a, b) = x.as_bounds();
            if x.is_singleton()
                || (!a.is_zero() && x.width_with(cx)?.adjusted() < a.adjusted() - p as i64 - 4)
            {
                return Ok(x);
            }
            let v = Bounds::singleton(midpoint(a, b, cx)?)?;
            let residual = self.residual(&v, cx)?;
            let step = residual.mul_with(&self.reciprocal(&x, cx)?, cx)?;
            let next = v
                .sub_with(&step, cx)?
                .intersection(x.clone())
                .ok_or(RealError::Unresolved)?;
            if next == x {
                return Err(RealError::Unresolved);
            }
            x = next;
        }
        Err(RealError::Unresolved)
    }
}

/// Near the median the normalized central mass at s=1 is at least
/// 1/4 and its graph is concave on [0,1], so s ≤ 4|δ|. Else for
/// s ≥ 1 the small tail is at most s^−ν/(νπ C_m) ≤ s^−ν.
pub(super) fn magnitude(
    at: &Endpoint,
    delta: Decimal,
    df: u32,
    high: bool,
    p: usize,
) -> Result<Bounds, RealError> {
    let w = p + p.div_ceil(2) + 48;
    let mut cx = Context::new(w).map_err(|_| RealError::Limit)?;
    let (center, tail, hi) = if delta.abs() <= CENTER {
        let center = Bounds::singleton(delta.abs())?;
        let hi = center.mul_with(&point(4)?, &mut cx)?.into_bounds().1;
        (center, None, hi)
    } else {
        // Larger magnitudes correspond to smaller tail probabilities.
        // Round the original coordinate or its complement directly.
        let mut work = cx.with_rounding(direction(!high));
        let (left, right) = coordinates(at, &mut work)?;
        let q = if delta < Decimal::ZERO { left } else { right };
        if !q.is_finite() || q <= Decimal::ZERO || q.adjusted() < -1_000_000_000_000 {
            return Err(RealError::Limit);
        }
        if df == 1 && q == QUARTER {
            return point(1);
        }
        let exponent = -q.adjusted().div_euclid(i64::from(df));
        let hi = Decimal::from_parts(false, 1u8.into(), exponent)?;
        let tail = Bounds::singleton(q)?;
        let center = Bounds::singleton(HALF)?.sub_with(&tail, &mut cx)?;
        (center, Some(tail), hi)
    };
    let mut limits = Limits::new(w);
    limits.max_terms = 2 * (4 * w + 9);
    let pi = series::pi(&mut cx, &mut Meter::new(limits))?;
    let m = df / 2;
    let norm = pi.mul_with(&cosine_factor(m, &mut cx)?, &mut cx)?;
    let target = Target {
        m,
        pi,
        center: center.mul_with(&norm, &mut cx)?,
        tail: tail.map(|q| q.mul_with(&norm, &mut cx)).transpose()?,
    };
    let s = target.solve(hi, p, &mut cx)?;
    Ok(s.mul_with(&point(df)?.sqrt_with(&mut cx)?, &mut cx)?)
}
