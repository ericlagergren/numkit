//! Oscillatory Ai and Bi from the normalized K integral on arg z = −π/3.

use super::STEPS;
use crate::{Context, ConversionError, Decimal, Interval, Rounding};

/// Directed real enclosures through the projection onto the real axis.
type Bounds = Interval<Decimal>;

/// An exact integer in interval arithmetic.
fn point(n: u32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

/// Both derivatives have magnitude at most one. Expand the certified
/// endpoint enclosures by the full phase width, even across extrema.
fn wave(phase: &Bounds, c: Context) -> Result<(Bounds, Bounds), ConversionError> {
    let (a, b) = phase.as_bounds();
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let width = up.sub(b, a);
    if width > Decimal::from(7) {
        // The phase enclosure already spans a full period.
        return Err(ConversionError::Range);
    }
    let (sl, cl) = down.sin_cos_certified(a);
    let (sh, ch) = up.sin_cos_certified(a);
    let mut expand = |l, h| Bounds::new(down.sub(&l, &width), up.add(&h, &width));
    Ok((expand(sl, sh)?, expand(cl, ch)?))
}

/// Project exp(iθ) times the finite expansion in powers of −i.
/// The complex remainder has norm at most the first omitted magnitude,
/// so either projection needs only that much absolute error.
fn project(phase: &Bounds, power: &Bounds, c: &mut Context) -> Result<Bounds, ConversionError> {
    let (sin, cos) = wave(phase, *c)?;
    let inverse = point(1)?.div_with(power, c)?;
    let mut a = point(1)?;
    let mut sum = cos.clone();
    for k in 0..STEPS {
        let (factor, divisor) = super::factors(k);
        let factor = Bounds::singleton(factor)?;
        let divisor = Bounds::singleton(divisor)?;
        let next = a
            .mul_with(&inverse, c)?
            .mul_with(&factor, c)?
            .div_with(&divisor, c)?;
        let h = next.as_bounds().1;
        if h >= a.as_bounds().1 || h.adjusted() < -(c.p as i64) || k + 1 == STEPS {
            return sum.add_with(&Bounds::new(-h, h.clone())?, c);
        }
        a = next;
        // Re(exp(iθ) (−i)^(k+1)) cycles through sin, −cos, −sin, cos.
        let weight = if k % 2 == 0 { &sin } else { &cos };
        let term = a.mul_with(weight, c)?;
        sum = match k % 4 {
            0 | 3 => sum.add_with(&term, c)?,
            _ => sum.sub_with(&term, c)?,
        };
    }
    Err(ConversionError::Range)
}

/// For x > 32 enclose Ai(−x) or Bi(−x). Obtain π from the directed
/// constant kernel for τ, and use the same enclosure for both factors.
pub(super) fn enclose(x: &Decimal, bi: bool, p: usize) -> Result<Bounds, ConversionError> {
    // For x ≥ 10^p the spacing at 2x√x/3 exceeds a turn. Adding or
    // subtracting π/4 cannot resolve the phase on this working grid.
    if x.adjusted() >= p as i64 {
        return Err(ConversionError::Range);
    }
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let u = Bounds::singleton(x.clone())?;
    let root = u.sqrt_with(c)?;
    let power = u.mul_with(&root, c)?;
    let zeta = power.mul_with(&point(2)?, c)?.div_with(&point(3)?, c)?;
    let tau = Bounds::new(
        c.with_rounding(Rounding::Floor).tau(),
        c.with_rounding(Rounding::Ceiling).tau(),
    )?;
    let shift = tau.div_with(&point(8)?, c)?;
    let phase = if bi {
        zeta.add_with(&shift, c)?
    } else {
        zeta.sub_with(&shift, c)?
    };
    let normal = tau
        .mul_with(&root, c)?
        .div_with(&point(2)?, c)?
        .sqrt_with(c)?;
    project(&phase, &power, c)?.div_with(&normal, c)
}
