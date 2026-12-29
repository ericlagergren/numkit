//! Invert the smaller tail with directed Newton intersections.

use super::{Law, point};
use crate::{
    Context, Decimal, Rounding,
    real::{
        Bounds, RealError,
        sets::beta::{Endpoint, coordinates, inverse::midpoint},
    },
};

/// The probability where the smaller tail changes sides.
const HALF: Decimal = Decimal::new(5, 1);

impl Law {
    /// For t = √(iX/j), F(t) ≤ 2 (√128 t)^i everywhere and
    /// F(t) ≥ 10^−3 t^i up to t = 1/10. A universal upper bracket
    /// is t = 64 by applying the first bound to 1/t with i,j swapped.
    fn start(&self, q: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
        let a = q.adjusted();
        let i = i64::from(self.i);
        let lo = Decimal::from_parts(false, 1u8.into(), a.div_euclid(i) - 2)?;
        let exponent = -(-a - 4).div_euclid(i);
        let hi = if exponent < 0 {
            Decimal::from_parts(false, 1u8.into(), exponent)?
        } else {
            Decimal::new(64, 0)
        };
        let t = Bounds::new(lo, hi)?;
        let scaled = t.square_with(cx)?.mul_with(&point(self.j)?, cx)?;
        Ok(scaled.div_with(&point(self.i)?, cx)?)
    }

    /// For any root r in X and midpoint v there exists ξ in X such
    /// that r = v − (CDF(v)−q)/PDF(ξ). The full density envelope
    /// accounts for a possible interior mode. X stays strictly positive.
    pub(in crate::real::sets::beta) fn solve(
        &self,
        q: Decimal,
        cx: &mut Context,
    ) -> Result<Bounds, RealError> {
        if !q.is_finite() || q <= Decimal::ZERO || q > HALF || q.adjusted() < -1_000_000_000_000 {
            return Err(RealError::Limit);
        }
        if self.i == self.j && q == HALF {
            return point(1);
        }
        let mut x = self.start(&q, cx)?;
        let target = Bounds::singleton(q)?;
        let goal = cx.precision() as i64 - 48;
        for _ in 0..4 * (cx.precision() + 8) {
            let (a, b) = x.as_bounds();
            if *a <= Decimal::ZERO {
                return Err(RealError::Unresolved);
            }
            if x.is_singleton() || x.width_with(cx)?.adjusted() < a.adjusted() - goal {
                return Ok(x);
            }
            let v = midpoint(a, b, cx)?;
            let residual = self.probability(&v, false, cx)?.sub_with(&target, cx)?;
            let derivative = self.envelope(x.clone(), cx)?;
            if *derivative.as_bounds().0 <= Decimal::ZERO {
                return Err(RealError::Unresolved);
            }
            let step = residual.div_with(&derivative, cx)?;
            let next = Bounds::singleton(v)?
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

/// To invert an upper tail swap the degrees and take the reciprocal.
/// A smaller answer then requires a larger root, and conversely.
pub(in crate::real::sets::beta) fn quantile(
    at: &Endpoint,
    df1: u32,
    df2: u32,
    upper: bool,
    out: Context,
) -> Result<Decimal, RealError> {
    let high = out.rounding == Rounding::Ceiling;
    let mut cx = Context::new(out.precision() + 36).map_err(|_| RealError::Limit)?;
    let coordinate = |up| {
        let mode = if up {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        };
        coordinates(at, &mut cx.with_rounding(mode))
    };
    let (p, _) = coordinate(high ^ upper)?;
    let (q, reciprocal) = if p > HALF {
        let (_, small) = coordinate(!(high ^ upper))?;
        (small, !upper)
    } else {
        (p, upper)
    };
    let (i, j) = if reciprocal { (df2, df1) } else { (df1, df2) };
    let law = Law::new(i, j, &mut cx)?;
    let mut root = law.solve(q, &mut cx)?;
    if reciprocal {
        if *root.as_bounds().0 <= Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        root = point(1)?.div_with(&root, &mut cx)?;
    }
    let (lo, hi) = root.into_bounds();
    Ok(if high { hi } else { lo })
}
