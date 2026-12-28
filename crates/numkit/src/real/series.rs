//! Series enclosures include both truncation and arithmetic error.
//!
//! Reduce exponential, sine, cosine and hyperbolic arguments to magnitude
//! at most one half. The default permits 32 halvings or 64 logarithm square roots.
//! Inverse circular functions use reciprocals and half angles.
//! Account for the remainder before undoing reduction so the restored
//! interval still encloses the exact value.

mod inverse;
pub(crate) use inverse::{Inverse, polar};

use crate::{
    Context, Decimal,
    real::{Bounds, RealError, adaptive::Meter},
};

/// Exact integer constant.
fn point(n: u64) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Every series below is evaluated on |x| <= 1/2. After the first omitted
/// term each successive absolute term is at most half its predecessor.
/// Thus twice the maximum absolute endpoint bounds the entire omitted
/// tail. The precision test only decides when to stop, never the error bound.
fn tail(term: &Bounds, cx: &mut Context) -> Result<Option<Bounds>, RealError> {
    let (lo, hi) = term.as_bounds();
    let r = if lo.total_cmp_abs(hi).is_gt() {
        lo.abs()
    } else {
        hi.abs()
    };
    if !r.is_zero() && r.adjusted() >= -(cx.precision() as i64) {
        return Ok(None);
    }
    let error = Bounds::new(-&r, r)?;
    Ok(Some(error.add_with(&error, cx)?))
}

/// Allow slightly more than the 3.322 terms per digit required by the
/// slowest geometric majorant. Precision is bounded by Context::MAX_PRECISION.
const fn terms(cx: &Context) -> u64 {
    4 * cx.precision() as u64 + 8
}

/// Largest argument magnitude the series accept.
const HALF: Decimal = Decimal::new(5, 1);

/// Whether every value has magnitude at most 1/2.
fn reduced(x: &Bounds) -> bool {
    let (lo, hi) = x.as_bounds();
    *lo >= -HALF && *hi <= HALF
}

/// atan (alternating) or atanh (same sign) via the odd powers of x.
pub(crate) fn odd_series(
    x: &Bounds,
    alternating: bool,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    if !reduced(x) {
        return Err(RealError::Unresolved);
    }
    let mut step = x.square_with(cx)?;
    if alternating {
        step = step.try_neg()?;
    }
    meter.term()?;
    let mut power = x.clone();
    let mut sum = x.clone();
    for j in 1..=terms(cx) {
        meter.term()?;
        power = power.mul_with(&step, cx)?;
        let term = power.div_with(&point(2 * j + 1)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            return Ok(sum.add_with(&error, cx)?);
        }
        sum = sum.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Machin's identity, pi = 16 atan(1/5) - 4 atan(1/239).
pub(crate) fn pi(cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let a = odd_series(&point(1)?.div_with(&point(5)?, cx)?, true, cx, meter)?;
    let b = odd_series(&point(1)?.div_with(&point(239)?, cx)?, true, cx, meter)?;
    Ok(a.mul_with(&point(16)?, cx)?
        .sub_with(&b.mul_with(&point(4)?, cx)?, cx)?)
}

/// Apply log(y) = 2 atanh((y-1)/(y+1)) after repeated square roots.
pub(crate) fn ln(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    if *hi <= Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if *lo <= Decimal::ZERO {
        return Err(RealError::Unresolved);
    }
    let mut y = x.clone();
    let one = point(1)?;
    let two = point(2)?;
    let limit = meter.reductions().max_square_roots;
    for n in 0..=limit {
        let (a, b) = y.as_bounds();
        if *a >= HALF && *b <= Decimal::new(15, 1) {
            let z = y.sub_with(&one, cx)?.div_with(&y.add_with(&one, cx)?, cx)?;
            let mut result = odd_series(&z, false, cx, meter)?.mul_with(&two, cx)?;
            for _ in 0..n {
                result = result.mul_with(&two, cx)?;
            }
            return Ok(result);
        }
        if n < limit {
            meter.square_root()?;
            let next = y.sqrt_with(cx)?;
            // At one digit the upper bound of sqrt(2) is 2 again.
            // Repeating the same step cannot improve either endpoint.
            if next == y {
                return Err(RealError::Unresolved);
            }
            y = next;
        }
    }
    // A smaller configured limit can leave a coarse interval crossing
    // either boundary even when the exact argument would fit.
    let (lo, hi) = y.as_bounds();
    if *hi < HALF || *lo > Decimal::new(15, 1) {
        Err(RealError::Limit)
    } else {
        Err(RealError::Unresolved)
    }
}

/// Reduce to [-1/2,1/2] without dividing by an approximate irrational.
fn halve(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<(Bounds, u32), RealError> {
    let mut y = x.clone();
    let two = point(2)?;
    let limit = meter.reductions().max_halvings;
    for n in 0..=limit {
        if reduced(&y) {
            return Ok((y, n));
        }
        if n < limit {
            meter.halving()?;
            y = y.div_with(&two, cx)?;
        }
    }
    // Cancellation can make a coarse interval straddle an argument limit.
    let (lo, hi) = y.as_bounds();
    if *lo > HALF || *hi < -HALF {
        Err(RealError::Limit)
    } else {
        Err(RealError::Unresolved)
    }
}

/// Exponential Taylor series followed by repeated squaring.
pub(crate) fn exp(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (y, halves) = halve(x, cx, meter)?;
    meter.term()?;
    let mut term = point(1)?;
    let mut sum = term.clone();
    for n in 1..=terms(cx) {
        meter.term()?;
        term = term.mul_with(&y, cx)?.div_with(&point(n)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            sum = sum.add_with(&error, cx)?;
            for _ in 0..halves {
                sum = sum.square_with(cx)?;
            }
            return Ok(sum);
        }
        sum = sum.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Split exp(i*y) or exp(y) into odd and even series. The absolute
/// exponential tail bounds both components. Both pairs obey the same
/// doubling identities s(2y) = 2sc and c(2y) = 2c² - 1.
pub(crate) fn pair(
    x: &Bounds,
    alternating: bool,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<(Bounds, Bounds), RealError> {
    let (y, halves) = halve(x, cx, meter)?;
    meter.term()?;
    let mut c = point(1)?;
    // Include the linear term even when it is below the absolute tail
    // threshold. This preserves relative accuracy for tiny arguments.
    meter.term()?;
    if y.is_singleton() && y.contains_zero() {
        return Ok((y, c));
    }
    let mut s = y.clone();
    let mut term = y.clone();
    for n in 2..=terms(cx) {
        meter.term()?;
        term = term.mul_with(&y, cx)?.div_with(&point(n)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            s = s.add_with(&error, cx)?;
            c = c.add_with(&error, cx)?;
            // cosh is at least one, even if the tail or interval
            // dependence would otherwise let its lower bound go below one.
            if !alternating && c.as_bounds().0 < &Decimal::ONE {
                c = Bounds::new(Decimal::ONE, c.into_bounds().1)?;
            }
            for _ in 0..halves {
                let sc = s.mul_with(&c, cx)?;
                s = sc.add_with(&sc, cx)?;
                let cc = c.square_with(cx)?;
                c = cc.add_with(&cc, cx)?.sub_with(&point(1)?, cx)?;
            }
            return Ok((s, c));
        }
        let sum = if n % 2 == 0 { &mut c } else { &mut s };
        *sum = if alternating && n % 4 >= 2 {
            sum.sub_with(&term, cx)?
        } else {
            sum.add_with(&term, cx)?
        };
    }
    Err(RealError::Limit)
}

/// Enclose the sine and cosine.
pub(crate) fn sin_cos(
    x: &Bounds,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<(Bounds, Bounds), RealError> {
    pair(x, true, cx, meter)
}

/// Sine of an argument in radians.
pub(crate) fn sin(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    Ok(sin_cos(x, cx, meter)?.0)
}

/// Cosine of an argument in radians.
pub(crate) fn cos(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    Ok(sin_cos(x, cx, meter)?.1)
}

/// Enclose the tangent.
pub(crate) fn tan(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (s, c) = sin_cos(x, cx, meter)?;
    crate::real::quotient(&s, &c, cx, meter)
}

/// Enclose the hyperbolic sine and cosine.
pub(crate) fn sinh_cosh(
    x: &Bounds,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<(Bounds, Bounds), RealError> {
    pair(x, false, cx, meter)
}

/// Enclose the hyperbolic sine.
pub(crate) fn sinh(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    Ok(sinh_cosh(x, cx, meter)?.0)
}

/// Enclose the hyperbolic cosine.
pub(crate) fn cosh(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    Ok(sinh_cosh(x, cx, meter)?.1)
}

/// Enclose the hyperbolic tangent, clipped to [−1, 1].
pub(crate) fn tanh(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (s, c) = sinh_cosh(x, cx, meter)?;
    let unit = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    s.div_with(&c, cx)?
        .intersection(unit)
        .ok_or(RealError::Arithmetic(crate::ConversionError::Invalid))
}
