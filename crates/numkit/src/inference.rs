//! Exact conditional tests for count tables and paired observations.
//!
//! Both tests return inclusive probabilities under a discrete null
//! distribution. Integer weights are compared directly, including ties.
//! Only the final ratio is reduced.
//!
//! ```
//! use numkit::{Rational, inference::{Alternative, fisher_exact, sign_test}};
//! let table = [[6,2],[1,4]];
//! assert_eq!(fisher_exact(table, Alternative::Greater)?, Rational::new(37,429)?);
//! let x = [5,4,3,0].map(Rational::from_integer);
//! let y = [const { Rational::ZERO }; 4];
//! let result = sign_test(&x,&y,Alternative::TwoSided)?;
//! assert_eq!((result.positive,result.negative,result.tied),(3,0,1));
//! assert_eq!(result.p_value,Rational::new(1,4)?);
//! # Ok::<(), numkit::ConversionError>(())
//! ```

use core::cmp::Ordering;

use crate::{BigUint, ConversionError, Rational, discrete::binomial, rank::Observation};

/// Historical observation limit, retained for compatibility. The tests
/// accept any total cell count or untied pair count that fits in `u32`.
pub const MAX_OBSERVATIONS: u32 = 20_000;

/// Direction of the alternative to an exact test's null hypothesis.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Alternative {
    /// Count values at or below the observed statistic.
    Less,
    /// Count values at or above the observed statistic.
    Greater,
    /// Count outcomes no more probable under the null than the observation.
    TwoSided,
}

/// Fisher's exact p-value for an independent 2 × 2 count table.
///
/// For `[[a,b],[c,d]]`, condition on both row and both column totals.
/// Under the null of no association, a follows a hypergeometric law.
/// [`Alternative::Greater`] tests for a larger top-left count (odds ratio
/// above one when defined). The two-sided sum includes both tails using
/// probability ordering, which can differ from twice the smaller tail.
/// A table completely determined by its margins gives one, even when
/// a row or column is empty.
///
/// Large margins can require many large integer products and a long
/// sweep over the support. Callers handling untrusted tables should
/// bound the margins to fit their time and memory budgets.
///
/// # Errors
///
/// Returns [`ConversionError::Range`] when the table total exceeds `u32::MAX`.
pub fn fisher_exact(
    table: [[u32; 2]; 2],
    alternative: Alternative,
) -> Result<Rational, ConversionError> {
    let [[a, b], [c, d]] = table;
    let n = table
        .into_iter()
        .flatten()
        .try_fold(0u32, |sum, x| sum.checked_add(x))
        .ok_or(ConversionError::Range)?;
    let row = a + b;
    let successes = a + c;
    let failures = b + d;
    let lo = row.saturating_sub(failures);
    let hi = row.min(successes);
    if lo == hi {
        return Ok(Rational::ONE);
    }
    let weight = |k| -> Result<BigUint, ConversionError> {
        Ok(binomial(successes, k)? * binomial(failures, row - k)?)
    };
    let observed = if alternative == Alternative::TwoSided {
        weight(a)?
    } else {
        BigUint::ZERO
    };
    let mut mass = weight(lo)?;
    let mut selected = BigUint::ZERO;
    for k in lo..=hi {
        let include = match alternative {
            Alternative::Less => k <= a,
            Alternative::Greater => k >= a,
            Alternative::TwoSided => mass <= observed,
        };
        if include {
            selected += &mass;
        }
        if k < hi {
            // The product of the two neighboring binomial ratios yields
            // the next integer mass. Here k < hi ≤ row, so k + 1 and
            // failures − (row − k) + 1 fit in u32 even at n = u32::MAX.
            // Multiply both factors in u64 before dividing.
            mass *= u64::from(successes - k) * u64::from(row - k);
            mass /= u64::from(k + 1) * u64::from(failures - (row - k) + 1);
        }
    }
    Rational::from_ratio(selected.into(), binomial(n, row)?)
}

/// Counts and exact p-value of a [paired sign test](sign_test).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SignTest {
    /// Number of pairs with a larger first value.
    pub positive: u32,
    /// Number of pairs with a smaller first value.
    pub negative: u32,
    /// Pairs excluded because the two values compare equal.
    pub tied: usize,
    /// Inclusive p-value for the requested alternative.
    pub p_value: Rational,
}

/// Compare two paired samples by the sign of x − y. Ties are discarded.
/// Under the null the remaining signs are independent and equiprobable,
/// so the count of positive signs has a Binomial(n, 1/2) distribution.
/// [`Alternative::Greater`] tests for a tendency toward x > y.
/// Comparisons never form a potentially overflowing difference.
/// For n untied pairs the denominator 2ⁿ takes n+1 bits. Allow time
/// and memory for the integer tail sum and fraction reduction.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for unequal lengths, unordered
/// finite pairs or no untied pairs, [`ConversionError::NonFinite`] for
/// a nonfinite input and [`ConversionError::Range`] for more than
/// `u32::MAX` untied pairs.
pub fn sign_test<T: Observation>(
    x: &[T],
    y: &[T],
    alternative: Alternative,
) -> Result<SignTest, ConversionError> {
    if x.len() != y.len() {
        return Err(ConversionError::Invalid);
    }
    let (mut positive, mut n, mut tied) = (0u32, 0u32, 0usize);
    for (a, b) in x.iter().zip(y) {
        if !a.is_finite_observation() || !b.is_finite_observation() {
            return Err(ConversionError::NonFinite);
        }
        let order = a.partial_cmp(b).ok_or(ConversionError::Invalid)?;
        if order == Ordering::Equal {
            tied += 1;
            continue;
        }
        n = n.checked_add(1).ok_or(ConversionError::Range)?;
        positive += u32::from(order == Ordering::Greater);
    }
    let negative = n - positive;
    if n == 0 {
        return Err(ConversionError::Invalid);
    }
    let total = BigUint::from(1u8) << n;
    let k = match alternative {
        Alternative::Less => positive,
        Alternative::Greater => negative,
        Alternative::TwoSided => positive.min(negative),
    };
    let mass = if k == n || (alternative == Alternative::TwoSided && positive == negative) {
        total.clone()
    } else if k > n / 2 {
        &total - lower_half(n, n - k - 1)
    } else if alternative == Alternative::TwoSided {
        lower_half(n, k) << 1u32
    } else {
        lower_half(n, k)
    };
    let p_value = Rational::from_ratio(mass.into(), total)?;
    Ok(SignTest {
        positive,
        negative,
        tied,
        p_value,
    })
}

/// Sum C(n,i) for 0 ≤ i ≤ k by the exact neighboring-term recurrence.
fn lower_half(n: u32, k: u32) -> BigUint {
    let mut term = BigUint::from(1u8);
    let mut sum = term.clone();
    for i in 0..k {
        term *= n - i;
        term /= i + 1;
        sum += &term;
    }
    sum
}
