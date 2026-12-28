//! Kronecker substitution for dense products.

use alloc::{vec, vec::Vec};

use num_bigint::Sign;

use super::{RationalPolynomial, clear_denominators, common_denominator};
#[cfg(has_allocator_api)]
use crate::allocator::Allocator;
use crate::{BigInt, BigUint, ConversionError, Rational, coeff::wide, operators::check};

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, RationalPolynomial) {
    /// The leading terms cannot cancel over the rationals.
    pub(super) fn product(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return self.zero_like();
        }
        let a = self.coefficients();
        let b = rhs.coefficients();
        let coefficients = packed(
            a,
            b,
            #[cfg(has_allocator_api)]
            self.allocator().clone(),
        )
        .unwrap_or_else(|| {
            check(schoolbook(
                a,
                b,
                None,
                #[cfg(has_allocator_api)]
                self.allocator().clone(),
            ))
        });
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
            return Ok(self.zero_like());
        }
        let coefficients = schoolbook(
            self.coefficients(),
            rhs.coefficients(),
            Some(limit),
            #[cfg(has_allocator_api)]
            self.allocator().clone(),
        )?;
        Ok(Self { coefficients })
    }
}

/// Terms at offsets i and j from the leading terms contribute at i+j.
fn schoolbook<#[cfg(has_allocator_api)] A: Allocator>(
    a: &[Rational],
    b: &[Rational],
    limit: Option<u64>,
    #[cfg(has_allocator_api)] allocator: A,
) -> Result<allocated!(A, Vec, Rational), ConversionError> {
    let n = a.len() + b.len() - 1;
    let mut out = vec_in!(n, allocator);
    out.resize(n, Rational::ZERO);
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
fn dense(a: &[Rational]) -> Option<(Vec<BigInt>, BigUint, u64)> {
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

/// Evaluate at B = 256^width using signed slots, least significant first.
/// Each negative slot borrows one from its more significant neighbor.
fn pack(a: Vec<BigInt>, width: usize) -> BigInt {
    let mut bytes = vec![0; width * a.len()];
    let mut borrow = false;
    for (slot, mut x) in bytes.chunks_exact_mut(width).zip(a.into_iter().rev()) {
        if borrow {
            x -= 1u8;
        }
        borrow = x.sign() == Sign::Minus;
        if borrow {
            slot.fill(0xff);
        }
        let digits = x.to_signed_bytes_le();
        slot.split_at_mut(digits.len()).0.copy_from_slice(&digits);
    }
    BigInt::from_signed_bytes_le(&bytes)
}

/// Clear denominators once, then use the existing large integer kernels.
/// Each output coefficient sums at most k products of magnitudes strictly
/// below 2^(a_bits + b_bits). A further sign bit makes every coefficient
/// strictly smaller than B/2 in magnitude, so decoding is unambiguous.
fn packed<#[cfg(has_allocator_api)] A: Allocator>(
    a: &[Rational],
    b: &[Rational],
    #[cfg(has_allocator_api)] allocator: A,
) -> Option<allocated!(A, Vec, Rational)> {
    let k = a.len().min(b.len());
    if k < 32 || a.len().max(b.len()) > 2 * k {
        return None;
    }
    let n = a.len() + b.len() - 1;
    let (a, da, a_bits) = dense(a)?;
    let (b, db, b_bits) = dense(b)?;
    let bits = a_bits + b_bits + u64::from((k - 1).ilog2() + 1) + 1;
    let width = usize::try_from(bits.div_ceil(8)).ok()?;
    let size = n.checked_mul(width)?;
    if size > isize::MAX as usize {
        return None;
    }
    let x = pack(a, width);
    let y = pack(b, width);
    let z = BigInt::from_biguint(
        x.sign() * y.sign(),
        wide::multiply(x.magnitude(), y.magnitude()),
    );
    let mut bytes = z.to_signed_bytes_le();
    bytes.resize(size, if z.sign() == Sign::Minus { 0xff } else { 0 });
    let denominator = da * db;
    let mut borrow = false;
    let mut out = vec_in!(n, allocator);
    for slot in bytes.chunks_exact(width) {
        let mut c = BigInt::from_signed_bytes_le(slot);
        let negative = c.sign() == Sign::Minus;
        if borrow {
            c += 1u8;
        }
        borrow = negative;
        out.push(check(Rational::from_ratio(c, denominator.clone())));
    }
    out.reverse();
    Some(out)
}
