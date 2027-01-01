//! The Laplace representations of ordinary and modified Bessel functions.

use super::{Bounds, Evaluation, constants, interval, oscillatory, point, recurrence, scaled};
use crate::math::certified_exp;
use crate::{BigInt, Context, ConversionError, Decimal, Rounding, coeff::fits};

/// The k-th term ratio after taking out phase and sign. It is common
/// to the real and imaginary axes of the normalized K integral.
fn next_term(a: &Bounds, inverse: &Bounds, first: bool, k: u64, c: &mut Context) -> Evaluation {
    let factor = (2 * u128::from(k) - 1)
        .pow(2)
        .abs_diff(4 * u128::from(first));
    a.mul_with(inverse, c)?
        .mul_with(&Bounds::finite_point(Decimal::from(factor)), c)?
        .div_with(&Bounds::finite_point(Decimal::from(8 * k)), c)
}

/// For orders zero and one the normalized K integral has a complex
/// remainder bounded by the first omitted magnitude from k = 1 on.
/// Project onto J or Y after rotating by (−i)^n and the phase x−π/4.
fn project(
    inverse: &Bounds,
    real: &Bounds,
    imag: &Bounds,
    first: bool,
    second: bool,
    c: &mut Context,
) -> Evaluation {
    let rotation = u32::from(first) + u32::from(second);
    let mut sum = match rotation {
        0 => real.clone(),
        1 => imag.clone(),
        _ => real.clone().try_neg()?,
    };
    let mut a = point(1)?;
    let terms = 2 * (c.p as u64 + 8);
    for k in 1..=terms {
        let next = next_term(&a, inverse, first, k, c)?;
        let h = next.as_bounds().1;
        if h >= a.as_bounds().1 || h.adjusted() < -(c.p as i64) || k == terms {
            // The unnormalized wave has modulus √2, strictly below two.
            let error = c.with_rounding(Rounding::Ceiling).mul(h, &Decimal::from(2));
            return sum.add_with(&Bounds::new(-&error, error)?, c);
        }
        a = next;
        // Each factor contributes −i except the first one at order one,
        // which contributes +i. Extract the imaginary component via −i.
        let index = (u64::from(rotation) + k + 2 * u64::from(first)) % 4;
        let wave = if index % 2 == 0 { real } else { imag };
        let term = a.mul_with(wave, c)?;
        sum = if index < 2 {
            sum.add_with(&term, c)?
        } else {
            sum.sub_with(&term, c)?
        };
    }
    Err(ConversionError::Range)
}

/// Compute sin and cos at the original argument before any rounding.
/// Factoring out 1/√(πx) leaves (cos x + sin x) + i(sin x − cos x).
pub(super) fn evaluate(x: &Decimal, n: u32, second: bool, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    if !c.reducible(x) || !fits(4 * p as u64 + 64) {
        return Err(ConversionError::Range);
    }
    let (sl, cl) = c.with_rounding(Rounding::Floor).sin_cos_certified(x);
    let (sh, ch) = c.with_rounding(Rounding::Ceiling).sin_cos_certified(x);
    let sin = Bounds::new(sl, sh)?;
    let cos = Bounds::new(cl, ch)?;
    let real = cos.add_with(&sin, c)?;
    let imag = sin.sub_with(&cos, c)?;
    let u = Bounds::singleton(x.clone())?.round_with(c)?;
    let inverse = point(1)?.div_with(&u, c)?;
    let start = project(&inverse, &real, &imag, n == 1, second, c)?;
    let value = if n < 2 {
        start
    } else {
        let one = project(&inverse, &real, &imag, true, second, c)?;
        recurrence(&u, n, false, start, one, c)?
    };
    let pi = constants::circle(p + 8, 1, 1);
    let pi = interval(BigInt::from(pi.lo), BigInt::from(pi.hi), p + 8)?;
    value.div_with(&pi.mul_with(&u, c)?.sqrt_with(c)?, c)
}

/// Bound the normalized K integral on the positive real axis. For
/// order zero the binomial coefficients alternate. For order one
/// the first nonconstant coefficient is positive. At k >= 1 the
/// derivative is decreasing in magnitude, so the first omitted term
/// bounds the integral remainder in its own direction.
fn real_axis(inverse: &Bounds, first: bool, c: &mut Context) -> Evaluation {
    let mut sum = point(1)?;
    let mut term = sum.clone();
    let terms = 2 * (c.p as u64 + 8);
    for k in 1..=terms {
        let next = next_term(&term, inverse, first, k, c)?;
        let upper = next.as_bounds().1;
        let negative = (k % 2 != 0) ^ first;
        if upper >= term.as_bounds().1 || upper.adjusted() < -(c.p as i64) || k == terms {
            let error = Bounds::new(Decimal::ZERO, upper.clone())?;
            return if negative {
                sum.sub_with(&error, c)
            } else {
                sum.add_with(&error, c)
            };
        }
        sum = if negative {
            sum.sub_with(&next, c)?
        } else {
            sum.add_with(&next, c)?
        };
        term = next;
    }
    Err(ConversionError::Range)
}

/// Factor out the common positive scale before the K order recurrence.
pub(super) fn modified(x: &Decimal, n: u32, p: usize) -> Evaluation {
    if !fits(4 * p as u64 + 64) {
        return Err(ConversionError::Range);
    }
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let u = Bounds::singleton(x.clone())?.round_with(c)?;
    let inverse = point(1)?.div_with(&u, c)?;
    let start = real_axis(&inverse, n == 1, c)?;
    let value = if n < 2 {
        start
    } else {
        let one = real_axis(&inverse, true, c)?;
        recurrence(&u, n, true, start, one, c)?
    };
    let half_pi = oscillatory::outward(c, Context::frac_pi_2)?;
    let root = half_pi.mul_with(&inverse, c)?.sqrt_with(c)?;
    // Preserve the final scale even when exp(-x) lies below the global
    // work exponent range. Only the destination may underflow here.
    let (mut lo, mut hi) =
        certified_exp::signed_bounds(x, p + 48, true).ok_or(ConversionError::Range)?;
    let exponent = lo.adjusted();
    lo.exp -= exponent;
    hi.exp -= exponent;
    let exponential = Bounds::new(lo, hi)?;
    scaled(
        value.mul_with(&root, c)?.mul_with(&exponential, c)?,
        exponent,
    )
}
