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

use crate::{
    BigUint, ConversionError, Rational,
    discrete::{self, binomial},
    rank::Observation,
};

/// Maximum total cell count or number of untied pairs. At this size the
/// smaller argument of every binomial coefficient after symmetry fits
/// the work limit of [`discrete::binomial`].
pub const MAX_OBSERVATIONS: u32 = 2 * discrete::MAX_BINOMIAL_TERMS;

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
/// # Errors
///
/// Returns [`ConversionError::Range`] when the total exceeds [`MAX_OBSERVATIONS`].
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
    if n > MAX_OBSERVATIONS {
        return Err(ConversionError::Range);
    }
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
            // the next integer mass. Multiply both factors before dividing.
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
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for unequal lengths, unordered
/// finite pairs or no untied pairs, [`ConversionError::NonFinite`] for
/// a nonfinite input and [`ConversionError::Range`] for more than
/// [`MAX_OBSERVATIONS`] untied pairs.
pub fn sign_test<T: Observation>(
    x: &[T],
    y: &[T],
    alternative: Alternative,
) -> Result<SignTest, ConversionError> {
    if x.len() != y.len() {
        return Err(ConversionError::Invalid);
    }
    let (mut positive, mut negative, mut tied) = (0u32, 0u32, 0usize);
    for (a, b) in x.iter().zip(y) {
        if !a.is_finite_observation() || !b.is_finite_observation() {
            return Err(ConversionError::NonFinite);
        }
        match a.partial_cmp(b).ok_or(ConversionError::Invalid)? {
            Ordering::Less => negative += 1,
            Ordering::Greater => positive += 1,
            Ordering::Equal => tied += 1,
        }
        if positive + negative > MAX_OBSERVATIONS {
            return Err(ConversionError::Range);
        }
    }
    let n = positive + negative;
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
