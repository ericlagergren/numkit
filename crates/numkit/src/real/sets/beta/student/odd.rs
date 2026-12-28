//! Standard Student law with ν = 2m+1. The density in the angle
//! atan(t/√ν) is cos(angle)^(2m) divided by π C_m, C_m = choose(2m,m)/4^m.

use crate::{
    Context, Decimal,
    real::{Bounds, Limits, RealError, adaptive::Meter, series},
};

/// Largest tangent used directly in the arctangent series.
const HALF: Decimal = Decimal::new(5, 1);

/// An exact integer.
fn point(n: u32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Integrate cos(angle)^(2m) from zero to atan(s) by parts.
/// Near one use atan(s) = π/4 + atan((s−1)/(s+1)).
fn central(
    s: Bounds,
    m: u32,
    pi: &Bounds,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    let one = point(1)?;
    let mut integral = if *s.as_bounds().1 <= HALF {
        series::odd_series(&s, true, cx, meter)?
    } else {
        let u = s.sub_with(&one, cx)?.div_with(&s.add_with(&one, cx)?, cx)?;
        pi.div_with(&point(4)?, cx)?
            .add_with(&series::odd_series(&u, true, cx, meter)?, cx)?
    };
    let denominator = one.add_with(&s.square_with(cx)?, cx)?;
    let mut power = s;
    for j in 1..=m {
        power = power.div_with(&denominator, cx)?;
        integral = integral
            .mul_with(&point(2 * j - 1)?, cx)?
            .add_with(&power, cx)?
            .div_with(&point(2 * j)?, cx)?;
    }
    Ok(integral)
}

/// For r = √ν / |t| < 1 integrate sin(angle)^(2m) from zero to atan(r).
/// Expanding (1−z²)^(-1/2) after z = sin(angle) gives a positive series.
fn tail(r: Bounds, m: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let square = r.square_with(cx)?;
    let denominator = point(1)?.add_with(&square, cx)?;
    // The exact y ≤ 1/2. Keep the geometric majorant valid even when
    // the quotient rounds up through 1/2. Evaluate √y separately so a
    // tiny r survives even when r² underflows.
    let y = square
        .div_with(&denominator, cx)?
        .intersection(Bounds::new(Decimal::ZERO, HALF)?)
        .ok_or(RealError::Unresolved)?;
    let root = r.div_with(&denominator.sqrt_with(cx)?, cx)?;
    let nu = 2 * m + 1;
    let mut power = point(1)?;
    let mut sum = power.div_with(&point(nu)?, cx)?;
    // At most 288 working digits. Each successive term is at most half
    // its predecessor, including the terms beyond the truncation.
    let cap = 4 * cx.precision() as u32 + 8;
    for j in 1..=cap {
        power = power
            .mul_with(&y, cx)?
            .mul_with(&point(2 * j - 1)?, cx)?
            .div_with(&point(2 * j)?, cx)?;
        let term = power.div_with(&point(nu + 2 * j)?, cx)?;
        let hi = term.as_bounds().1;
        if j == cap || hi.is_zero() || hi.adjusted() < -(cx.precision() as i64) {
            let omitted = Bounds::new(Decimal::ZERO, hi.clone())?;
            sum = sum.add_with(&omitted.add_with(&omitted, cx)?, cx)?;
            break;
        }
        sum = sum.add_with(&term, cx)?;
    }
    for _ in 0..m {
        sum = sum.mul_with(&y, cx)?;
    }
    Ok(sum.mul_with(&root, cx)?)
}

/// Evaluate both extrema once, sharing the angle normalization. The
/// cumulative probability increases and the survival probability decreases.
pub(super) fn bounds(
    t: &Bounds,
    df: u32,
    upper: bool,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let half = Bounds::singleton(HALF)?;
    if t.is_singleton() && t.contains_zero() {
        return Ok(half);
    }
    // Two Machin series and at most one atan series at each endpoint.
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 4 * (4 * cx.precision() + 9);
    let mut meter = Meter::new(limits);
    let pi = series::pi(cx, &mut meter)?;
    let root = point(df)?.sqrt_with(cx)?;
    let m = df / 2;
    // m ≤ 31, so even the numerator before division fits in i128.
    let mut binomial = 1i128;
    for j in 1..=m {
        binomial = binomial * i128::from(4 * j - 2) / i128::from(j);
    }
    let factor = Bounds::singleton(Decimal::new(binomial, 0))?
        .div_with(&Bounds::singleton(Decimal::new(4i128.pow(m), 0))?, cx)?;
    let norm = pi.mul_with(&factor, cx)?;
    let mut endpoint = |v: &Decimal| -> Result<Bounds, RealError> {
        if v.is_zero() {
            return Ok(half.clone());
        }
        let x = Bounds::singleton(v.abs())?;
        let small = if x.as_bounds().0 <= root.as_bounds().1 {
            let area = central(x.div_with(&root, cx)?, m, &pi, cx, &mut meter)?;
            half.sub_with(&area.div_with(&norm, cx)?, cx)?
        } else {
            let area = tail(root.div_with(&x, cx)?, m, cx)?;
            area.div_with(&norm, cx)?
        }
        .intersection(Bounds::new(Decimal::ZERO, HALF)?)
        .ok_or(RealError::Unresolved)?;
        if upper ^ (*v < Decimal::ZERO) {
            Ok(small)
        } else {
            Ok(point(1)?.sub_with(&small, cx)?)
        }
    };
    let (lo, hi) = t.as_bounds();
    let left = endpoint(lo)?;
    if t.is_singleton() {
        return Ok(left);
    }
    Ok(left.hull(endpoint(hi)?))
}
