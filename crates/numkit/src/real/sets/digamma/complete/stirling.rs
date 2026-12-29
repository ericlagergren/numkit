//! Log gamma on the positive axis, with a signed integral remainder.

use super::super::evaluate::{endpoint, log};
use crate::{
    Context, Decimal, Rounding,
    discrete::bernoulli,
    real::{Bounds, Limits, RealError, adaptive::Meter, series},
};

/// Exact small integer.
fn point(n: u32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Shift x to t ≥ 3w. Keep log x separate so very small x cannot
/// underflow during accumulation. Only factors ≥ 1 enter the product.
fn shift(x: &Decimal, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
    let steps = 3 * cx.precision() as u32;
    let exact = Bounds::singleton(x.clone())?;
    if *x >= Decimal::from(steps) {
        return Ok((exact, point(0)?));
    }
    let a = exact.round_with(cx)?;
    let mut product = point(1)?;
    for j in 1..steps {
        let factor = a.add_with(&point(j)?, cx)?;
        product = product.mul_with(&factor, cx)?;
    }
    let correction = log(&exact, *cx)?.add_with(&log(&product, *cx)?, cx)?;
    Ok((a.add_with(&point(steps)?, cx)?, correction))
}

/// Stirling's expansion follows by integrating the digamma expansion
/// from t to infinity. The signed remainder is again bounded by the
/// first omitted term, here B₂ᵣ / (2r (2r−1) t^(2r−1)).
fn stirling(t: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 8 * cx.precision() + 18;
    let two = point(2)?;
    let twice_pi = series::pi(cx, &mut Meter::new(limits))?.mul_with(&two, cx)?;
    let constant = log(&twice_pi, *cx)?.div_with(&two, cx)?;
    let s = t.sub_with(&Bounds::singleton(Decimal::new(5, 1))?, cx)?;
    let main = s.mul_with(&log(t, *cx)?, cx)?.sub_with(t, cx)?;
    let mut sum = main.add_with(&constant, cx)?;
    let mut power = point(1)?.div_with(t, cx)?;
    let square = power.square_with(cx)?;
    let cutoff = 8 - cx.precision() as i64;
    for r in 1..=96 {
        let coefficient = Bounds::from_rational(&bernoulli(2 * r)?, cx)?;
        let divisor = point(2 * r * (2 * r - 1))?;
        let term = coefficient.mul_with(&power, cx)?.div_with(&divisor, cx)?;
        let (lo, hi) = term.as_bounds();
        let small = |x: &Decimal| x.is_zero() || x.adjusted() < cutoff;
        if r == 96 || (small(lo) && small(hi)) {
            return Ok(sum.add_with(&term.hull(point(0)?), cx)?);
        }
        sum = sum.add_with(&term, cx)?;
        power = power.mul_with(&square, cx)?;
    }
    Err(RealError::Limit)
}

/// Return ln Γ(x) with extra digits retained before exponentiation.
pub(super) fn log_gamma(x: &Decimal, p: usize) -> Result<Bounds, RealError> {
    let mut work = Context::new(p + 32).map_err(|_| RealError::Limit)?;
    if *x >= Decimal::new(5, 1) && *x <= Decimal::new(25, 1) {
        let k = Decimal::from(if *x < Decimal::new(15, 1) { 1 } else { 2 });
        if *x == k {
            return point(0);
        }
        // Preserve displacement before rounding x, even thousands of
        // places from one or two. On [1/2, 5/2], 0 < ψ′ ≤ 4 + 2.
        let a = work.with_rounding(Rounding::Floor).sub(x, &k);
        let b = work.with_rounding(Rounding::Ceiling).sub(x, &k);
        let lost = -a.adjusted().max(b.adjusted());
        if lost > p as i64 + 10 {
            let d = Bounds::new(a, b)?;
            let tangent = endpoint(&k, work)?.mul_with(&d, &mut work)?;
            let tail = d.square_with(&mut work)?.mul_with(&point(3)?, &mut work)?;
            return Ok(tangent.add_with(&tail.hull(point(0)?), &mut work)?);
        }
        work = Context::new(p + 32 + lost as usize).map_err(|_| RealError::Limit)?;
    }
    let (t, correction) = shift(x, &mut work)?;
    Ok(stirling(&t, &mut work)?.sub_with(&correction, &mut work)?)
}
