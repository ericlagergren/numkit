//! Rational powers with exact roots and bounded working significands.

use super::{Bounds, Height, Meter, RealEndpoint, RealError, check_overflow};
use crate::{BigUint, FloatContext, Rational};

/// Prove a positive integer is a perfect qth power. A nontrivial root
/// is at least two, so its power has at least q + 1 bits. Reject impossible
/// degrees before converting to the integer root kernel's index type.
/// The floor root's verification power has at most the input's bit length.
fn root(x: BigUint, q: &BigUint) -> Option<BigUint> {
    if x == BigUint::ONE || q == &BigUint::ONE {
        return Some(x);
    }
    if q >= &BigUint::from(x.bits()) {
        return None;
    }
    let degree = u32::try_from(q).ok()?;
    let y = x.nth_root(degree);
    (y.pow(degree) == x).then_some(y)
}

/// Given x > 0 and reduced exponent m/q, x^(m/q) is rational exactly
/// when each prime valuation of x is divisible by q. The reduced parts
/// of x are coprime, so check them separately. Invert *before* projection
/// for m < 0, e.g. (1/27)^(-1/3) has the exact integer base 3.
pub(super) fn reduced_base(x: Rational, exponent: &Rational) -> Option<Rational> {
    if x <= Rational::ZERO {
        return None;
    }
    let q = exponent.denominator();
    let (n, d) = x.into_parts();
    let mut a = root(n.into_parts().1, &q)?;
    let mut b = root(d, &q)?;
    if exponent.is_sign_negative() {
        core::mem::swap(&mut a, &mut b);
    }
    Rational::from_ratio(a.into(), b).ok()
}

/// Raise the positive reduced root to |m|. Each bit extends the prefix k
/// to 2k or 2k+1. Round each operation outwards at pass precision instead
/// of expanding the exact numerator and denominator to O(|m|) bits.
/// Both operands are nonnegative, so an overflowing lower product proves
/// range failure (the root must exceed one and the prefix can only grow).
pub(super) async fn enclose<T: RealEndpoint>(
    base: &Rational,
    exponent: &Rational,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<(Bounds<T>, Height), RealError> {
    let power = exponent.numerator().into_parts().1;
    if power == BigUint::ZERO || base == &Rational::ONE {
        return Ok((Bounds::singleton(T::ONE)?, Height::rational(&Rational::ONE)));
    }
    let factor = Bounds::from_rational(base, cx)?;
    let mut result = factor.clone();
    for bit in (0..power.bits() - 1).rev() {
        meter.halving().await?;
        let lower = result.as_bounds().0;
        result = result.square_with(cx).inspect_err(|_| {
            check_overflow::<T>(cx, |c| c.mul(lower, lower));
        })?;
        if power.bit(bit) {
            result = result.mul_with(&factor, cx).inspect_err(|_| {
                check_overflow::<T>(cx, |c| c.mul(result.as_bounds().0, factor.as_bounds().0));
            })?;
        }
    }
    Ok((result, Height::rational(base).positive_power(&power)))
}
