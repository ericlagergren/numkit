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

#[cfg(feature = "stats")]
mod distribution;
use alloc::vec::Vec;

#[cfg(feature = "stats")]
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
/// This historical limit is retained for callers that use this work size.
/// [`binomial`] itself accepts every pair of `u32` arguments.
pub const MAX_BINOMIAL_TERMS: u32 = 10_000;
/// Largest index representable by the argument type of [`fibonacci`].
pub const MAX_FIBONACCI: u32 = u32::MAX;
/// Largest argument for [`harmonic`].
pub const MAX_HARMONIC: u32 = u32::MAX;
/// Historical even index limit for [`bernoulli`], retained for compatibility.
/// The exact recurrence no longer enforces it.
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
/// Returns zero when k exceeds n. All `u32` arguments are accepted.
/// Allow memory for the integer products as well as the final coefficient.
///
/// # Errors
///
/// The return type is retained for compatibility. No arguments return an error.
pub fn binomial(n: u32, k: u32) -> Result<BigUint, ConversionError> {
    if k > n {
        return Ok(BigUint::ZERO);
    }
    // BigUint stores large values in a vector of machine words. Allow
    // half its bit capacity for extra limbs and shifts. The incoming
    // coefficient takes at most n+1 bits, then each factor adds at most
    // 32 bits. Use u128 because even the capacity in bits can exceed u64.
    const BLOCK: u32 = {
        let words = isize::MAX as u128 / size_of::<usize>() as u128;
        let bits = words * usize::BITS as u128;
        let count = (bits / 2 - (u32::MAX as u128 + 1)) / u32::BITS as u128;
        assert!(count > 0);
        if count > u32::MAX as u128 {
            u32::MAX
        } else {
            count as u32
        }
    };
    Ok(binomial_blocks(n, k.min(n - k), BLOCK))
}

/// After j factors the accumulator is C(n−k+j, j), so each block
/// quotient is exact. Requires k ≤ n/2 and a positive block length.
fn binomial_blocks(n: u32, k: u32, block: u32) -> BigUint {
    let mut value = BigUint::ONE;
    let mut j = 0;
    while j < k {
        let end = j + block.min(k - j);
        // end+1 fits after symmetry. Take the last numerator factor
        // separately since it can equal u32::MAX.
        let last = n - k + end;
        value *= product(n - k + j + 1, last) * last;
        value /= product(j + 1, end + 1);
        j = end;
    }
    value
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
/// Returns [`ConversionError::Range`] if the allocator refuses the row
/// vector or a lower bound on its initial coefficient storage. Later
/// integer allocations can still exhaust memory. Odd indices need no row.
pub fn bernoulli(n: u32) -> Result<Rational, ConversionError> {
    match n {
        0 => return Ok(Rational::ONE),
        1 => return Rational::new(-1, 2),
        _ if n % 2 == 1 => return Ok(Rational::ZERO),
        _ => {}
    }
    bernoulli_even(n)
}

/// Even positive coefficient for a directed Euler–Maclaurin expansion.
/// The series chooses its own order from the required remainder.
pub(crate) fn bernoulli_even(n: u32) -> Result<Rational, ConversionError> {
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
    let half = u64::from(m / 2);
    let bytes = usize::try_from((half * half).div_ceil(8)).map_err(|_| ConversionError::Range)?;
    Vec::<u8>::new()
        .try_reserve_exact(bytes)
        .map_err(|_| ConversionError::Range)?;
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

#[cfg(test)]
mod tests {
    use super::{BigUint, binomial_blocks};

    #[test]
    fn binomial_block_boundaries() {
        // Advance along the row by one column, independently of the
        // product trees, and force both full and partial blocks.
        for n in [0, 1, 62, 63, u32::MAX] {
            let mut expected = BigUint::ONE;
            for k in 0..=(n / 2).min(32) {
                for block in [1, 2, 7, 16, 31, u32::MAX] {
                    assert_eq!(binomial_blocks(n, k, block), expected);
                }
                expected *= n - k;
                expected /= k + 1;
            }
        }
    }
}
