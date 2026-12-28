//! Kronecker substitution for dense products.

use alloc::{vec, vec::Vec};

mod kronecker;

use super::{RationalPolynomial, clear_denominators, common_denominator};
use crate::{BigInt, ConversionError, Rational, coeff::wide, operators::check};

impl RationalPolynomial {
    /// The leading terms cannot cancel over the rationals.
    pub(super) fn product(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let a = self.coefficients();
        let b = rhs.coefficients();
        let coefficients = packed(a, b).unwrap_or_else(|| check(schoolbook(a, b, None)));
        Self { coefficients }
    }

    /// Convolve in descending order, limiting the absolute numerator and
    /// denominator of every input and running sum after reduction. A later
    /// cancellation may have brought a sum back within the limit. Individual
    /// products and additions may need more temporary space.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a zero limit and
    /// [`ConversionError::Range`] if a component exceeds the limit.
    pub fn checked_mul_with_max_bits(
        &self,
        rhs: &Self,
        limit: u64,
    ) -> Result<Self, ConversionError> {
        self.check_inputs(rhs, limit)?;
        if self.is_zero() || rhs.is_zero() {
            return Ok(Self::ZERO);
        }
        let coefficients = schoolbook(self.coefficients(), rhs.coefficients(), Some(limit))?;
        Ok(Self { coefficients })
    }
}

/// Terms at offsets i and j from the leading terms contribute at i+j.
fn schoolbook(
    a: &[Rational],
    b: &[Rational],
    limit: Option<u64>,
) -> Result<Vec<Rational>, ConversionError> {
    let mut out = vec![Rational::ZERO; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if *x == Rational::ZERO {
            continue;
        }
        for (slot, y) in out.iter_mut().skip(i).zip(b) {
            if *y == Rational::ZERO {
                continue;
            }
            *slot += x * y;
            if let Some(bits) = limit {
                slot.check_bits(bits)?;
            }
        }
    }
    Ok(out)
}

/// Avoid packing short or sparse inputs and replicating a single huge
/// component or a large least common denominator across every slot.
fn dense(a: &[Rational]) -> Option<kronecker::Cleared> {
    let mut terms = 0;
    let mut words = 0;
    for x in a {
        if *x != Rational::ZERO {
            terms += 1;
            words += x.numerator_limbs().len() + x.denominator_limbs().len();
        }
    }
    if terms * 4 < a.len() {
        return None;
    }
    let limit = 4 * 64 * (words / terms) as u64;
    let d = common_denominator(a, limit);
    if d.bits() > limit {
        return None;
    }
    let values = clear_denominators(a, &d);
    let bits = values.iter().map(BigInt::bits).max()?;
    (bits <= limit).then_some((values, d, bits))
}

/// Clear denominators once, then use the existing large integer kernels.
fn packed(a: &[Rational], b: &[Rational]) -> Option<Vec<Rational>> {
    let k = a.len().min(b.len());
    if k < 32 || a.len().max(b.len()) > 2 * k {
        return None;
    }
    kronecker::multiply(dense(a)?, dense(b)?, wide::multiply)
}
