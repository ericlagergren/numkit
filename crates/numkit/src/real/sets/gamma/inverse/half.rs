//! Interval Newton refinement for s = n + 1/2, df = 2s.

use super::{super::half::endpoint, midpoint};
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, RealError, adaptive::Meter, series},
};

/// P(s,x) ≤ 2 x^s, and on [0,1] P(s,x) ≥ (x/64)^s / 3.
/// For Q use the bound 2^64 exp(−x/2) from the exponential moment.
fn start(t: &Decimal, df: u32, upper: bool) -> Result<Bounds, RealError> {
    let a = i32::try_from(t.adjusted()).map_err(|_| RealError::Limit)?;
    if upper {
        let cap = Decimal::from(2 * (64 - 3 * a));
        return Ok(Bounds::new(Decimal::new(1, 2), cap)?);
    }
    let d = df as i32;
    let lo = Decimal::new(1, -(2 * (a - 1)).div_euclid(d));
    let bound = Decimal::new(64, (-2 * (a + 2)).div_euclid(d));
    // Q(s,2s) ≤ 1/2 by Markov, so df = 2s always suffices.
    let hi = if bound <= Decimal::ONE {
        bound
    } else {
        Decimal::from(df)
    };
    Ok(Bounds::new(lo, hi)?)
}

/// Γ(n+1/2) = √π ∏_{j=1}^n (j−1/2).
fn normalization(n: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 8 * cx.precision() + 18;
    let mut y = series::pi(cx, &mut Meter::new(limits))?.sqrt_with(cx)?;
    for j in 1..=n {
        let factor = Decimal::new(i128::from(j) * 10 - 5, 1);
        y = y.mul_with(&Bounds::singleton(factor)?, cx)?;
    }
    Ok(y)
}

/// Enclose the positive derivative of P(s,x)−t or t−Q(s,x) on
/// the entire bracket. All powers remain positive within the budget.
fn derivative(x: &Bounds, n: u32, gamma: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut y = x.clone().try_neg()?.exp_with(cx)?;
    for _ in 0..n {
        y = y.mul_with(x, cx)?;
    }
    let denominator = gamma.mul_with(&x.sqrt_with(cx)?, cx)?;
    Ok(y.div_with(&denominator, cx)?)
}

/// Refine a half-integer gamma quantile and return the requested bracket endpoint.
pub(super) fn solve(
    t: Decimal,
    df: u32,
    upper: bool,
    high: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    let n = df / 2;
    let mut x = start(&t, df, upper)?;
    let target = Bounds::singleton(t)?;
    let gamma = normalization(n, &mut cx)?;
    let goal = cx.precision() as i64 - 12;
    for _ in 0..4 * cx.precision() {
        let (a, b) = x.as_bounds();
        if *a <= Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        if x.is_singleton() || x.width_with(&mut cx)?.adjusted() < a.adjusted() - goal {
            return Ok(if high { b } else { a }.clone());
        }
        let v = midpoint(a, b, &mut cx)?;
        cx.clear_status();
        let y = endpoint(&v, n, upper, &mut cx)?;
        let residual = if upper {
            target.sub_with(&y, &mut cx)?
        } else {
            y.sub_with(&target, &mut cx)?
        };
        let slope = derivative(&x, n, &gamma, &mut cx)?;
        if *slope.as_bounds().0 <= Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        // By the mean value theorem v − residual(v) / slope(X)
        // contains the root even when the residual straddles zero.
        let step = residual.div_with(&slope, &mut cx)?;
        let next = Bounds::singleton(v)?
            .sub_with(&step, &mut cx)?
            .intersection(x.clone())
            .ok_or(RealError::Unresolved)?;
        if next == x {
            return Err(RealError::Unresolved);
        }
        x = next;
    }
    Err(RealError::Unresolved)
}
