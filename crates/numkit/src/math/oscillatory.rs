//! Enclosures for the oscillatory tails of Si, Ci and the Fresnel integrals.

use crate::{
    Context, ConversionError, Decimal, Interval,
    Rounding::{Ceiling, Floor},
    Small, Status,
    interval::directed,
};

/// Interval arithmetic with a scratch context and no caller flags.
type Bound = Interval<Decimal>;

/// A directed enclosure or a working arithmetic failure.
type Result<T> = core::result::Result<T, ConversionError>;

/// Positive integer or decimal represented as a point interval.
pub(super) fn point(x: Decimal) -> Result<Bound> {
    Bound::singleton(x)
}

/// Bound a constant or a function rounded in either direction.
pub(super) fn outward(c: &mut Context, f: impl Fn(&mut Context) -> Decimal) -> Result<Bound> {
    Bound::new(directed(c, Floor, &f)?, directed(c, Ceiling, f)?)
}

/// Enclose the even or odd part of the rotated tail, normalized by its
/// leading term. If G is gamma distributed with shape a, both bounds are
/// moments of 1/(1+(G/z)^2). The odd moment has shape a+1 because its
/// leading factor a/z has been removed. `twice_shape` is 2a or 2a+2.
fn moment(inverse_square: &Bound, twice_shape: u8, c: &mut Context) -> Result<Bound> {
    let mut term = point(Decimal::ONE)?;
    let mut sum = term.clone();
    let cutoff = Decimal::raw(false, Small(1), -(c.p as i64));
    let mut shape = u64::from(twice_shape);
    let mut negative = true;
    loop {
        let product = u128::from(shape) * (u128::from(shape) + 2);
        let mut factor = Decimal::from(product.checked_mul(25).ok_or(ConversionError::Range)?);
        factor.exp = -2;
        let factor = point(factor)?;
        let next = term.mul_with(inverse_square, c)?.mul_with(&factor, c)?;
        let first_omitted = next.as_bounds().1;
        // For every y >= 0, the finite geometric remainder of
        // 1/(1+y) has the omitted term's sign and magnitude < y^k.
        if *first_omitted < cutoff {
            let remainder = Bound::new(Decimal::ZERO, first_omitted.clone())?;
            return if negative {
                sum.sub_with(&remainder, c)
            } else {
                sum.add_with(&remainder, c)
            };
        }
        // Never continue past the least term. The caller can use the
        // convergent series when this expansion cannot resolve the tail.
        if first_omitted >= term.as_bounds().1 {
            return Err(ConversionError::Range);
        }
        sum = if negative {
            sum.sub_with(&next, c)?
        } else {
            sum.add_with(&next, c)?
        };
        term = next;
        negative = !negative;
        shape = shape.checked_add(4).ok_or(ConversionError::Range)?;
    }
}

/// For z > 0, write the rotated tail as i exp(iz) times A−i B, before
/// multiplying by its prefactor. For Ci/Si, a=1 and z=x. For Fresnel,
/// a=1/2 and z=πx²/2. Details are in docs/math/oscillatory-tails.md.
pub(super) fn components(
    inverse: &Bound,
    sine: &Bound,
    cosine: &Bound,
    half_shape: bool,
    imaginary: bool,
    c: &mut Context,
) -> Result<Bound> {
    let inverse_square = inverse.square_with(c)?;
    let twice_shape = if half_shape { 1 } else { 2 };
    let even = moment(&inverse_square, twice_shape, c)?;
    let mut odd = moment(&inverse_square, twice_shape + 2, c)?.mul_with(inverse, c)?;
    if half_shape {
        odd = odd.mul_with(&point(Decimal::new(5, 1))?, c)?;
    }
    if imaginary {
        cosine
            .mul_with(&even, c)?
            .add_with(&sine.mul_with(&odd, c)?, c)
    } else {
        cosine
            .mul_with(&odd, c)?
            .sub_with(&sine.mul_with(&even, c)?, c)
    }
}

/// Round a strict, nonzero enclosure using one-sided endpoint limits.
/// Reject an interior rounded value, which could be the exact result.
pub(super) fn project(
    c: &mut Context,
    mut lo: Decimal,
    mut hi: Decimal,
    neg: bool,
) -> Option<Decimal> {
    if lo >= hi || (lo <= Decimal::ZERO && hi >= Decimal::ZERO) {
        return None;
    }
    if neg {
        (lo, hi) = (-hi, -lo);
    }
    let mut trial = *c;
    trial.clear_status();
    let a = trial.near(&lo, false);
    let flags = trial.clear_status();
    let b = trial.near(&hi, true);
    if (a <= lo || a >= hi)
        && a.total_cmp(&b).is_eq()
        && flags == trial.status()
        && flags.contains(Status::INEXACT)
        && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
    {
        c.raise(flags);
        Some(a)
    } else {
        None
    }
}
