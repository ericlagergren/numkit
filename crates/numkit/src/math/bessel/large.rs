//! Large-argument first-kind expansions and range checks.

use super::{Bounds, certified_exp, fits, oscillatory, scaled};
use crate::{Context, ConversionError, Decimal, Rounding, Small, math::oscillatory::point};

/// Directed result or a working arithmetic failure.
type Evaluation = Result<Bounds, ConversionError>;

/// A single positive series term gives a lower bound. For k=floor(x/3),
/// AM–GM gives a term greater than (5/2)^(n+2k) when x >= 16(n+1).
pub(super) fn overflows(c: &Context, x: &Decimal, n: u32) -> bool {
    let cutoff = (16 * (i128::from(n) + 1)).max(4 * (i128::from(c.emax) + 3));
    *x >= Decimal::from(cutoff)
}

/// Check the argument against the order and working precision bounds.
pub(super) fn available(x: &Decimal, n: u32, modified: bool, p: usize) -> bool {
    let n = u128::from(n);
    let p = p as u128;
    // x >= n²/16 bounds the integrated Hankel remainder factor.
    let size = if modified {
        32 * (n + p + 8)
    } else {
        (2 * p + 1).max(8 * (n + 1))
    };
    *x >= Decimal::from(size.max((n * n).div_ceil(16)))
}

/// Apply the common Hankel multiplier, with its sign kept separately.
/// The factor is evaluated before rounding to working precision.
fn advance(
    term: &Bounds,
    inverse: &Bounds,
    n: u32,
    k: u64,
    c: &mut Context,
) -> Result<(Bounds, bool), ConversionError> {
    let n = 2 * u128::from(n);
    let odd = 2 * u128::from(k) - 1;
    let factor = n.pow(2).abs_diff(odd.pow(2));
    let next = term
        .mul_with(inverse, c)?
        .mul_with(&point(Decimal::from(factor))?, c)?
        .div_with(&point(Decimal::from(8 * k))?, c)?;
    Ok((next, n < odd))
}

/// Project the phase after rotation by an integer power of −i.
fn component(real: &Bounds, imag: &Bounds, rotation: u32) -> Evaluation {
    match rotation {
        0 => Ok(real.clone()),
        1 => Ok(imag.clone()),
        2 => real.clone().try_neg(),
        _ => imag.clone().try_neg(),
    }
}

/// Enclose the projected ordinary Hankel series before amplitude scaling.
fn ordinary(x: &Decimal, inverse: &Bounds, n: u32, c: &mut Context) -> Evaluation {
    if !c.reducible(x) {
        return Err(ConversionError::Range);
    }
    let (sl, cl) = c.with_rounding(Rounding::Floor).sin_cos_certified(x);
    let (sh, ch) = c.with_rounding(Rounding::Ceiling).sin_cos_certified(x);
    let sin = Bounds::new(sl, sh)?;
    let cos = Bounds::new(cl, ch)?;
    let real = cos.add_with(&sin, c)?;
    let imag = sin.sub_with(&cos, c)?;
    let mut rotation = n % 4;
    let mut sum = component(&real, &imag, rotation)?;
    let mut term = point(Decimal::ONE)?;
    let last = 2 * (c.p as u64 + 8);
    for k in 1..=last {
        let (next, negative) = advance(&term, inverse, n, k, c)?;
        let hi = next.as_bounds().1;
        // The integrated Taylor remainder is at most e^8 times the first
        // omitted magnitude (and at most that magnitude once k >= n).
        // Projection multiplies the error by at most sqrt(2).
        let past_order = k >= u64::from(n);
        if hi.adjusted() < -(c.p as i64) - 5
            || (past_order && hi >= term.as_bounds().1)
            || k == last
        {
            let factor = if past_order { 2 } else { 20_000 };
            let error = c
                .with_rounding(Rounding::Ceiling)
                .mul(hi, &Decimal::from(factor));
            return sum.add_with(&Bounds::new(-&error, error)?, c);
        }
        term = next;
        rotation = (rotation + if negative { 1 } else { 3 }) % 4;
        sum = sum.add_with(&term.mul_with(&component(&real, &imag, rotation)?, c)?, c)?;
    }
    Err(ConversionError::Range)
}

/// Remove e^x / sqrt(2πx) and enclose the remaining positive integral.
fn modified(inverse: &Bounds, n: u32, c: &mut Context) -> Evaluation {
    let mut sum = point(Decimal::ONE)?;
    let mut term = sum.clone();
    let mut up = c.with_rounding(Rounding::Ceiling);
    let mut factor = Decimal::from(2);
    let mut subtract = false;
    let last = 2 * (c.p as u64 + 8);
    for k in 1..=last {
        let (next, negative) = advance(&term, inverse, n, k, c)?;
        factor = up.mul(&factor, &Decimal::from(2));
        // For t <= x, derivatives of (1-t/(2x))^(n-1/2) are
        // bounded by 2^(k+1) times their value at zero. The actual and
        // polynomial tails on t >= x together are below the fixed error.
        let local = up.mul(next.as_bounds().1, &factor);
        if local.adjusted() < -(c.p as i64) || k == last {
            let remote = Decimal::raw(false, Small(1), -(c.p as i64) - 4);
            let error = up.add(&local, &remote);
            return sum.add_with(&Bounds::new(-&error, error)?, c);
        }
        term = next;
        subtract ^= !negative;
        sum = if subtract {
            sum.sub_with(&term, c)?
        } else {
            sum.add_with(&term, c)?
        };
    }
    Err(ConversionError::Range)
}

/// Restore the amplitude, keeping the exponential scale separate from
/// work arithmetic so only the destination can overflow.
pub(super) fn evaluate(x: &Decimal, n: u32, is_modified: bool, p: usize) -> Evaluation {
    if !fits(4 * p as u64 + 128) {
        return Err(ConversionError::Range);
    }
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let u = point(x.clone())?.round_with(c)?;
    let inverse = point(Decimal::ONE)?.div_with(&u, c)?;
    if is_modified {
        let value = modified(&inverse, n, c)?;
        let half_pi = oscillatory::outward(c, Context::frac_pi_2)?;
        let twice_pi = half_pi.mul_with(&point(Decimal::from(4))?, c)?;
        let amplitude = inverse.div_with(&twice_pi, c)?.sqrt_with(c)?;
        let w = p + 16 + x.adjusted() as usize;
        let (mut lo, mut hi) = certified_exp::bounds(x, w).ok_or(ConversionError::Range)?;
        let scale = lo.adjusted();
        lo.exp -= scale;
        hi.exp -= scale;
        let exponential = Bounds::new(lo, hi)?;
        let (lo, hi) = value
            .mul_with(&amplitude, c)?
            .mul_with(&exponential, c)?
            .into_bounds();
        scaled(lo, hi, scale)
    } else {
        let value = ordinary(x, &inverse, n, c)?;
        let half_pi = oscillatory::outward(c, Context::frac_pi_2)?;
        let pi = half_pi.mul_with(&point(Decimal::from(2))?, c)?;
        value.mul_with(&inverse.div_with(&pi, c)?.sqrt_with(c)?, c)
    }
}
