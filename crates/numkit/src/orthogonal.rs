//! Exact values of classical orthogonal polynomials at rational arguments.
//!
//! All scalar functions take a `u32` degree. Chebyshev uses binary doubling,
//! while the other families can require linearly many recurrence steps.
//! Limit degrees and input bit lengths for untrusted data. Even a few
//! exact rational operations can exhaust memory.
//!
//! ```
//! use numkit::{Rational, orthogonal::{chebyshev_t, legendre}};
//! let x = Rational::new(1, 2)?;
//! assert_eq!(chebyshev_t(3, &x)?, -Rational::ONE);
//! assert_eq!(legendre(2, &x)?, Rational::new(-1, 8)?);
//! # Ok::<(), numkit::ConversionError>(())
//! ```

use crate::{ConversionError, Rational};

mod minimax;
mod series;

pub use minimax::ChebyshevMinimaxBounds;
pub use series::{ChebyshevSeries, ChebyshevTruncation};

/// Historical degree limit retained for callers sizing work. The scalar
/// functions no longer enforce this limit.
pub const MAX_DEGREE: u32 = 10_000;

/// Start with P₀ = 1. Each step receives k, Pₖ₋₁ and Pₖ₋₂.
fn recurrence(
    n: u32,
    first: impl FnOnce() -> Rational,
    step: impl Fn(i128, &Rational, &Rational) -> Result<Rational, ConversionError>,
) -> Result<Rational, ConversionError> {
    if n == 0 {
        return Ok(Rational::ONE);
    }
    let (mut previous, mut current) = (Rational::ONE, first());
    // The inclusive iterator ends without forming n + 1. Widen before
    // coefficient arithmetic, including 2k at the last step.
    for k in 2..=n {
        let next = step(i128::from(k), &current, &previous)?;
        previous = current;
        current = next;
    }
    Ok(current)
}

/// Count bits in a reduced component without copying a large integer.
fn component_bits(mut words: impl DoubleEndedIterator<Item = u64> + ExactSizeIterator) -> u128 {
    match words.next_back() {
        None => 0,
        Some(high) => words.len() as u128 * 64 + u128::from(64 - high.leading_zeros()),
    }
}

/// For 2x = p/q and n > 0, qⁿ divides each reduced denominator.
/// For |x| ≥ 1 each absolute numerator is at least (|p|/2)ⁿ.
/// For |x| < 1 the q bound already dominates. See docs/math/orthogonal.md.
fn check_chebyshev_size(n: u32, twice: &Rational) -> Result<(), ConversionError> {
    let p = component_bits(twice.numerator_limbs()).saturating_sub(2);
    let q = component_bits(twice.denominator_limbs()).saturating_sub(1);
    // num-bigint counts bits in u64. On 32-bit targets each Vec<u32>
    // also has a byte length bounded by isize::MAX.
    let limit = if cfg!(target_pointer_width = "32") {
        (isize::MAX as u128 / size_of::<u32>() as u128) * u128::from(u32::BITS)
    } else {
        u128::from(u64::MAX)
    };
    if p.max(q) * u128::from(n) >= limit {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Read the index from the high bit down. After prefix k the state is
/// (Uₖ₋₁, Uₖ), starting at (U₋₁, U₀). No doubled index is materialized.
fn chebyshev(n: u32, x: &Rational, second_kind: bool) -> Result<Rational, ConversionError> {
    if n == 0 {
        return Ok(Rational::ONE);
    }
    if n == 1 {
        return Ok(if second_kind { x + x } else { x.clone() });
    }
    let twice = x + x;
    check_chebyshev_size(n, &twice)?;
    let (mut v, mut u) = (Rational::ZERO, Rational::ONE);
    for bit in (0..u32::BITS - n.leading_zeros()).rev() {
        let even = &u * &u - &v * &v;
        if n & (1 << bit) == 0 {
            let previous = &v * ((&u + &u) - &twice * &v);
            (v, u) = (previous, even);
        } else {
            let next = &u * (&twice * &u - (&v + &v));
            (v, u) = (even, next);
        }
    }
    Ok(if second_kind { u } else { u - x * v })
}

/// Chebyshev polynomial of the first kind, Tₙ(cos θ) = cos(nθ).
///
/// # Errors
///
/// Returns [`ConversionError::Range`] if a lower bound proves the result
/// exceeds integer storage. Remaining allocations may exhaust memory.
pub fn chebyshev_t(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    chebyshev(n, x, false)
}

/// Chebyshev polynomial of the second kind, U₀ = 1, U₁ = 2x.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] if a lower bound proves the result
/// exceeds integer storage. Remaining allocations may exhaust memory.
pub fn chebyshev_u(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    chebyshev(n, x, true)
}

/// Legendre polynomial, normalized by Pₙ(1) = 1.
///
/// # Errors
///
/// The result type is retained for compatibility. All degrees are accepted.
pub fn legendre(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    if *x == Rational::ONE || *x == -Rational::ONE {
        return Ok(if n.is_multiple_of(2) {
            Rational::ONE
        } else {
            x.clone()
        });
    }
    if !n.is_multiple_of(2) && *x == Rational::ZERO {
        return Ok(Rational::ZERO);
    }
    recurrence(
        n,
        || x.clone(),
        |k, p, q| {
            let top = Rational::from_integer(2 * k - 1) * x * p - Rational::from_integer(k - 1) * q;
            top.checked_div(&Rational::from_integer(k))
        },
    )
}

/// Both Hermite families vanish at zero for odd degree. For degree 2m
/// their magnitudes at zero are at least (2m−1)!! ≥ m!.
const fn hermite_at_zero(n: u32) -> Result<Option<Rational>, ConversionError> {
    if !n.is_multiple_of(2) {
        return Ok(Some(Rational::ZERO));
    }
    #[cfg(target_pointer_width = "32")]
    if n / 2 > crate::discrete::MAX_FACTORIAL {
        return Err(ConversionError::Range);
    }
    Ok(None)
}

/// Physicists' Hermite polynomial Hₙ for the weight exp(−x²).
/// H₀ = 1, H₁ = 2x.
///
/// # Errors
///
/// On 32-bit targets returns [`ConversionError::Range`] when the factorial
/// lower bound at zero exceeds integer storage.
pub fn hermite_h(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    if *x == Rational::ZERO
        && let Some(value) = hermite_at_zero(n)?
    {
        return Ok(value);
    }
    let twice = x + x;
    recurrence(
        n,
        || twice.clone(),
        |k, p, q| Ok(&twice * p - Rational::from_integer(2 * (k - 1)) * q),
    )
}

/// Probabilists' Hermite polynomial Heₙ for the weight exp(−x²/2).
/// He₀ = 1, He₁ = x.
///
/// # Errors
///
/// On 32-bit targets returns [`ConversionError::Range`] when the factorial
/// lower bound at zero exceeds integer storage.
pub fn hermite_he(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    if *x == Rational::ZERO
        && let Some(value) = hermite_at_zero(n)?
    {
        return Ok(value);
    }
    recurrence(
        n,
        || x.clone(),
        |k, p, q| Ok(x * p - Rational::from_integer(k - 1) * q),
    )
}

/// Laguerre polynomial Lₙ, normalized by Lₙ(0) = 1.
///
/// # Errors
///
/// The result type is retained for compatibility. All degrees are accepted.
pub fn laguerre(n: u32, x: &Rational) -> Result<Rational, ConversionError> {
    generalized_laguerre(n, &Rational::ZERO, x)
}

/// Binomial(n + a, n) for a > −1. Symmetry makes a small integral
/// parameter cheap even at maximum degree. Never form n + a in u32.
fn endpoint(n: u32, a: &Rational) -> Result<Rational, ConversionError> {
    let degree = Rational::from_integer(i128::from(n));
    let (terms, base) = if a.is_integer() && a < &degree {
        // Validation and integrality give 0 ≤ a < n, hence one word at most.
        (a.numerator_limbs().next().unwrap_or(0) as u32, &degree)
    } else {
        (n, a)
    };
    let mut value = Rational::ONE;
    for k in 1..=terms {
        let index = Rational::from_integer(i128::from(k));
        value = (value * (base + &index)).checked_div(&index)?;
    }
    Ok(value)
}

/// Generalized Laguerre polynomial Lₙ⁽ᵅ⁾ for α > −1.
/// The first degree is 1 + α − x.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for α ≤ −1.
pub fn generalized_laguerre(
    n: u32,
    alpha: &Rational,
    x: &Rational,
) -> Result<Rational, ConversionError> {
    if *alpha <= -Rational::ONE {
        return Err(ConversionError::Invalid);
    }
    if *x == Rational::ZERO {
        return endpoint(n, alpha);
    }
    recurrence(
        n,
        || Rational::ONE + alpha - x,
        |k, p, q| {
            let a = Rational::from_integer(2 * k - 1) + alpha - x;
            let b = Rational::from_integer(k - 1) + alpha;
            (a * p - b * q).checked_div(&Rational::from_integer(k))
        },
    )
}

/// Jacobi polynomial Pₙ(α, β) for α, β > −1, with weight
/// (1−x)ᵅ(1+x)ᵝ. At x = 1 the value is binomial(n+α, n).
/// Setting both parameters to zero gives [`legendre`].
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for either parameter ≤ −1.
pub fn jacobi(
    n: u32,
    alpha: &Rational,
    beta: &Rational,
    x: &Rational,
) -> Result<Rational, ConversionError> {
    if *alpha <= -Rational::ONE || *beta <= -Rational::ONE {
        return Err(ConversionError::Invalid);
    }
    if n == 0 {
        return Ok(Rational::ONE);
    }
    if *x == Rational::ONE {
        return endpoint(n, alpha);
    }
    if *x == -Rational::ONE {
        let value = endpoint(n, beta)?;
        return Ok(if n.is_multiple_of(2) { value } else { -value });
    }
    if !n.is_multiple_of(2) && *x == Rational::ZERO && alpha == beta {
        return Ok(Rational::ZERO);
    }
    let sum = alpha + beta;
    let difference = alpha - beta;
    let two = Rational::from_integer(2);
    let first = (&difference + (&sum + &two) * x).checked_div(&two)?;
    // Start at degree two so all denominator factors are positive even
    // for α + β = −1, where the recurrence at degree one degenerates.
    let delta = difference * &sum;
    recurrence(
        n,
        || first,
        |k, p, q| {
            let index = Rational::from_integer(k);
            let u = Rational::from_integer(2 * k) + &sum;
            let v = &u - &two;
            let a = (&u - Rational::ONE) * (&u * &v * x + &delta);
            let j = &index - Rational::ONE;
            let b = &two * (&j + alpha) * (&j + beta) * &u;
            let d = &two * &index * (&index + &sum) * v;
            (a * p - b * q).checked_div(&d)
        },
    )
}
