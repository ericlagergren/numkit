//! Exact discrete functions for nonnegative integer arguments.
//!
//! Factorials, binomial coefficients and Fibonacci numbers return [`BigUint`]. Harmonic
//! and Bernoulli numbers return reduced [`Rational`] values. These
//! functions require `alloc` and apply no decimal rounding.
//! [`Binomial`] gives exact masses and tail probabilities for a rational
//! success probability and selects quantiles by integer comparison.
//!
//! ```
//! use numkit::{BigUint, Rational, discrete};
//! assert_eq!(discrete::factorial(5)?, BigUint::from(120u8));
//! assert_eq!(discrete::binomial(6, 2)?, BigUint::from(15u8));
//! assert_eq!(discrete::fibonacci(10)?, BigUint::from(55u8));
//! assert_eq!(discrete::harmonic(4)?, Rational::new(25, 12)?);
//! assert_eq!(discrete::bernoulli(1)?, Rational::new(-1, 2)?);
//! # Ok::<(), numkit::ConversionError>(())
//! ```

mod distribution;
use alloc::vec::Vec;

pub use distribution::Binomial;

use crate::{BigInt, BigUint, ConversionError, Rational, math::gamma::factorial as product};

/// Largest argument for [`factorial`].
pub const MAX_FACTORIAL: u32 = 100_000;
/// Maximum number of factors after applying binomial symmetry.
pub const MAX_BINOMIAL_TERMS: u32 = 10_000;
/// Largest index representable by the argument type of [`fibonacci`].
pub const MAX_FIBONACCI: u32 = u32::MAX;
/// Largest argument for [`harmonic`].
pub const MAX_HARMONIC: u32 = u32::MAX;
/// Historical even index limit for [`bernoulli`], retained for compatibility.
/// The exact recurrence no longer enforces it.
pub const MAX_EVEN_BERNOULLI: u32 = 1_024;

/// The product of the integers from one through n. The empty product is one.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] above [`MAX_FACTORIAL`].
pub fn factorial(n: u32) -> Result<BigUint, ConversionError> {
    if n > MAX_FACTORIAL {
        return Err(ConversionError::Range);
    }
    Ok(product(1, n + 1))
}

/// The number of unordered k-element subsets of an n-element set.
/// Returns zero when k exceeds n.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] when min(k, n−k) exceeds
/// [`MAX_BINOMIAL_TERMS`] for k ≤ n.
pub fn binomial(n: u32, k: u32) -> Result<BigUint, ConversionError> {
    if k > n {
        return Ok(BigUint::ZERO);
    }
    let k = k.min(n - k);
    if k == 0 {
        return Ok(BigUint::from(1u8));
    }
    if k > MAX_BINOMIAL_TERMS {
        return Err(ConversionError::Range);
    }
    // Take n separately so that the exclusive upper limit fits even
    // when n is u32::MAX. The quotient of the products is exact.
    Ok((product(n - k + 1, n) * n) / product(1, k + 1))
}

/// The nth Fibonacci number, with F₀ = 0, F₁ = 1 and Fₙ₊₂ = Fₙ₊₁ + Fₙ.
///
/// Every `u32` index is accepted. Fast doubling takes one step per
/// significant bit of the index, at most 32 steps. The number of bits
/// in the result grows linearly with n. Choose an index that fits the
/// available time and memory.
///
/// # Errors
///
/// The return type is retained for compatibility. No index returns an error.
pub fn fibonacci(n: u32) -> Result<BigUint, ConversionError> {
    // For the prefix k read so far, keep (F_k, F_{k+1}).
    let (mut a, mut b) = (BigUint::ZERO, BigUint::from(1u8));
    for bit in (0..u32::BITS - n.leading_zeros()).rev() {
        let even = &a * ((&b << 1u32) - &a);
        let odd = &a * &a + &b * &b;
        (a, b) = if n & (1 << bit) == 0 {
            (even, odd)
        } else {
            let next = even + &odd;
            (odd, next)
        };
    }
    Ok(a)
}

/// The sum of 1/j over 1 ≤ j ≤ n. The empty sum is zero.
/// The balanced sum takes n−1 rational additions when n is positive.
/// Choose n to allow time and memory for the reduced fractions and
/// the arithmetic workspace.
///
/// # Errors
///
/// Every `u32` index is accepted. All denominators are positive.
pub fn harmonic(n: u32) -> Result<Rational, ConversionError> {
    if n == 0 {
        return Ok(Rational::ZERO);
    }
    reciprocals(1, n)
}

/// The inclusive endpoint can be u32::MAX. In a nonsingleton range
/// lo ≤ mid < hi, so both halves are nonempty and mid + 1 fits.
fn reciprocals(lo: u32, hi: u32) -> Result<Rational, ConversionError> {
    if lo == hi {
        return Rational::new(1, u128::from(lo));
    }
    let mid = lo.midpoint(hi);
    Ok(reciprocals(lo, mid)? + reciprocals(mid + 1, hi)?)
}

#[test]
fn last_reciprocals() -> Result<(), ConversionError> {
    let n = u32::MAX;
    let mut expected = Rational::ZERO;
    for offset in 0..=16 {
        expected += Rational::new(1, u128::from(n - offset))?;
        assert_eq!(reciprocals(n - offset, n)?, expected);
    }
    Ok(())
}

/// The Bernoulli number Bₙ defined by the generating function
/// t/(exp(t) − 1). In particular B₀ = 1, **B₁ = −1/2**, and all
/// higher odd indices give zero.
///
/// At even n > 0 the tangent recurrence updates a row of n/2 integers
/// in quadratic time measured in integer operations. Allow memory for
/// all their growing magnitudes and arithmetic workspace.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] if even a lower bound on the initial
/// row exceeds the address space or its vector cannot be reserved. Later
/// integer allocations can still exhaust memory. Odd indices need no row.
pub fn bernoulli(n: u32) -> Result<Rational, ConversionError> {
    match n {
        0 => return Ok(Rational::ONE),
        1 => return Rational::new(-1, 2),
        _ if n % 2 == 1 => return Ok(Rational::ZERO),
        _ => {}
    }
    // T_m = (−1)^(m−1) 2^n (2^n − 1) B_n / n, where n = 2m.
    let m = n / 2;
    let numerator = BigInt::from(tangent(m)? * n);
    let power = BigUint::from(1u8) << n;
    Rational::from_ratio(
        if m % 2 == 1 { numerator } else { -numerator },
        (&power - 1u8) * power,
    )
}

/// Tangent number of positive index m. If P₀(t) = t and
/// Pᵣ₊₁(t) = (1 + t²) Pᵣ′(t), row k, column j stores the coefficient
/// of t^(j−k+1) in P_{j+k−2}. The first row holds (j−1)! and the last
/// diagonal entry is the linear coefficient in P_{2m−2}.
fn tangent(m: u32) -> Result<BigUint, ConversionError> {
    // The last floor(m/2) entries of the first row are at least
    // floor(m/2)! each. Since r! ≥ 2^(r−1), they need at least
    // floor(m/2)^2 bits in total, even before allocation overhead.
    let half = u128::from(m / 2);
    if half * half > 8u128 << usize::BITS {
        return Err(ConversionError::Range);
    }
    let mut row = Vec::new();
    row.try_reserve_exact(m as usize)
        .map_err(|_| ConversionError::Range)?;
    let mut value = BigUint::from(1u8);
    for j in 1..=m {
        row.push(value.clone());
        value *= j;
    }
    for k in 2..=m {
        // The preceding entry is already in row k and the current entry
        // still belongs to row k−1. At j = k the first multiplier is zero.
        let mut previous = &BigUint::ZERO;
        for (offset, entry) in row.iter_mut().skip(k as usize - 1).enumerate() {
            *entry *= offset + 2;
            *entry += previous * offset;
            previous = entry;
        }
    }
    Ok(row.pop().unwrap_or_default())
}
