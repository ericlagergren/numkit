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

/// Largest [`factorial`] index whose result fits the integer storage type.
/// This does not guarantee sufficient memory for the result or workspace.
pub const MAX_FACTORIAL: u32 = if cfg!(target_pointer_width = "32") {
    // BigUint uses Vec<u32> here, at most floor(isize::MAX / 4) limbs.
    // The bit lengths of this factorial and the next are 17,179,869,127
    // and 17,179,869,156, straddling the 17,179,869,152-bit capacity.
    618_821_159
} else {
    u32::MAX
};
/// Maximum number of factors after applying binomial symmetry.
pub const MAX_BINOMIAL_TERMS: u32 = 10_000;
/// Largest index representable by the argument type of [`fibonacci`].
pub const MAX_FIBONACCI: u32 = u32::MAX;
/// Largest argument for [`harmonic`].
pub const MAX_HARMONIC: u32 = 10_000;
/// Largest even index for [`bernoulli`]. All odd indices are inexpensive.
pub const MAX_EVEN_BERNOULLI: u32 = 1_024;

/// The product of the integers from one through n. The empty product is one.
/// Choose n to allow space for both the result and multiplication workspace.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] above [`MAX_FACTORIAL`] on 32-bit
/// targets. On 64-bit targets every `u32` index is accepted.
pub fn factorial(n: u32) -> Result<BigUint, ConversionError> {
    #[cfg(target_pointer_width = "32")]
    if n > MAX_FACTORIAL {
        return Err(ConversionError::Range);
    }
    if n == 0 {
        return Ok(BigUint::ONE);
    }
    // Keep the exclusive endpoint representable even for u32::MAX.
    Ok(product(1, n) * n)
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
///
/// # Errors
///
/// Returns [`ConversionError::Range`] above [`MAX_HARMONIC`].
pub fn harmonic(n: u32) -> Result<Rational, ConversionError> {
    if n > MAX_HARMONIC {
        return Err(ConversionError::Range);
    }
    if n == 0 {
        return Ok(Rational::ZERO);
    }
    reciprocals(1, n + 1)
}

/// Sum a nonempty half-open range with comparable operand sizes in
/// each addition. Rational addition cancels common denominator factors.
fn reciprocals(lo: u32, hi: u32) -> Result<Rational, ConversionError> {
    if hi - lo == 1 {
        return Rational::new(1, u128::from(lo));
    }
    let mid = lo.midpoint(hi);
    Ok(reciprocals(lo, mid)? + reciprocals(mid, hi)?)
}

/// The Bernoulli number Bₙ defined by the generating function
/// t/(exp(t) − 1). In particular B₀ = 1, **B₁ = −1/2**, and all
/// higher odd indices give zero.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] for even indices above
/// [`MAX_EVEN_BERNOULLI`]. Odd indices require no recurrence.
pub fn bernoulli(n: u32) -> Result<Rational, ConversionError> {
    match n {
        0 => return Ok(Rational::ONE),
        1 => return Rational::new(-1, 2),
        _ if n % 2 == 1 => return Ok(Rational::ZERO),
        _ if n > MAX_EVEN_BERNOULLI => return Err(ConversionError::Range),
        _ => {}
    }
    // T_m = (−1)^(m−1) 2^n (2^n − 1) B_n / n, where n = 2m.
    let m = n / 2;
    let numerator = BigInt::from(tangent(m) * n);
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
fn tangent(m: u32) -> BigUint {
    let mut row = Vec::with_capacity(m as usize);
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
    row.pop().unwrap_or_default()
}
