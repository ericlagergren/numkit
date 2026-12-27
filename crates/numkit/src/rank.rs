//! Exact rank correlations for paired decimal and rational samples.
//!
//! Both functions preserve the input order and use numerical equality for
//! ties, including signed zeros and equal decimals with different scales.
//! The two columns can have different types. Each call takes O(n log n)
//! comparisons and O(n) extra words.
//!
//! The exact result is a [`QuadraticSurd`]. Use its
//! [`as_rational`](QuadraticSurd::as_rational) method for rational results,
//! [`to_f64`](QuadraticSurd::to_f64) for nearest-even binary output or
//! [`enclose`](QuadraticSurd::enclose) for outward decimal bounds.
//!
//! ```
//! use numkit::{Fixed32, Rational, rank};
//!
//! let x = [1, 2, 3].map(Fixed32::<0>::from_raw);
//! let y = [3, 1, 2].map(Rational::from_integer);
//! assert_eq!(rank::spearman(&x, &y)?.as_rational(), Some(&Rational::new(-1, 2)?));
//! assert_eq!(rank::kendall_tau_b(&x, &y)?.as_rational(), Some(&Rational::new(-1, 3)?));
//! # Ok::<(), numkit::ConversionError>(())
//! ```

use alloc::vec::Vec;
use core::cmp::Ordering;

use crate::{
    ConversionError, DecimalClassify, QuadraticSurd, Rational, Rational32, Rational64, Rational128,
    Rational256,
};

/// Values that can be ranked by numerical order. Finite observations
/// must be totally ordered by `partial_cmp`, with equal values tied.
pub trait Observation: PartialOrd {
    /// Whether this observation is finite. Defaults to true for types
    /// with no special values.
    fn is_finite_observation(&self) -> bool {
        true
    }
}

impl<T: DecimalClassify> Observation for T {
    fn is_finite_observation(&self) -> bool {
        self.is_finite()
    }
}

impl Observation for Rational32 {}
impl Observation for Rational64 {}
impl Observation for Rational128 {}
impl Observation for Rational256 {}
impl Observation for Rational {}

/// Doubled midrank minus one, together with the original pair.
struct Row<'a, X, Y> {
    /// First observation.
    x: &'a X,
    /// Second observation.
    y: &'a Y,
    /// Number strictly below y plus the number at or below it.
    rank: usize,
}

/// Sort by y, assign common ranks to ties, then sort by x. Also return
/// the number of pairs with unequal y values.
fn ranked<'a, X: Observation, Y: Observation>(
    x: &'a [X],
    y: &'a [Y],
) -> Result<(Vec<Row<'a, X, Y>>, i128), ConversionError> {
    if x.is_empty() || x.len() != y.len() {
        return Err(ConversionError::Invalid);
    }
    if x.iter().any(|v| !v.is_finite_observation()) || y.iter().any(|v| !v.is_finite_observation())
    {
        return Err(ConversionError::NonFinite);
    }
    let mut rows = Vec::new();
    rows.try_reserve_exact(x.len())
        .map_err(|_| ConversionError::Range)?;
    rows.extend(x.iter().zip(y).map(|(x, y)| Row { x, y, rank: 0 }));
    // All observations are finite, so comparisons are ordered.
    rows.sort_unstable_by(|a, b| a.y.partial_cmp(b.y).unwrap_or(Ordering::Equal));
    let mut start = 0;
    let mut unequal = 0;
    for group in rows.chunk_by_mut(|a, b| a.y == b.y) {
        // Each observation pairs with all earlier, strictly smaller values.
        unequal += start as i128 * group.len() as i128;
        let rank = 2 * start + group.len();
        start += group.len();
        for row in group {
            row.rank = rank;
        }
    }
    rows.sort_unstable_by(|a, b| a.x.partial_cmp(b.x).unwrap_or(Ordering::Equal));
    Ok((rows, unequal))
}

/// Preserve the sign of xy and square the normalized magnitude exactly.
/// Multiply after conversion to rationals so neither product has a word limit.
fn normalized(xy: i128, xx: i128, yy: i128) -> Result<QuadraticSurd, ConversionError> {
    let square = Rational::new(xy, xx as u128)? * Rational::new(xy, yy as u128)?;
    let root = QuadraticSurd::sqrt(square)?;
    Ok(if xy < 0 { -root } else { root })
}

/// Spearman's ρ, the Pearson correlation of the average ranks of tied values.
///
/// # Errors
///
/// Empty or unequal lengths give [`ConversionError::Invalid`], a nonfinite
/// value gives [`ConversionError::NonFinite`] and a constant column gives
/// [`ConversionError::DivisionByZero`]. Returns [`ConversionError::Range`]
/// if scratch allocation fails or a centered sum of squares exceeds `i128`.
pub fn spearman<X: Observation, Y: Observation>(
    x: &[X],
    y: &[Y],
) -> Result<QuadraticSurd, ConversionError> {
    let (rows, _) = ranked(x, y)?;
    let n = rows.len() as i128;
    let (mut xx, mut xy, mut yy) = (0i128, 0i128, 0i128);
    let mut start = 0;
    for group in rows.chunk_by(|a, b| a.x == b.x) {
        // Twice the mean rank is n + 1. Centering cancels the offset of one.
        let a = (2 * start + group.len()) as i128 - n;
        start += group.len();
        for row in group {
            let b = row.rank as i128 - n;
            // Each magnitude is below n <= isize::MAX. Cauchy-Schwarz bounds
            // the cross sum by the larger of the two checked square sums.
            xx = xx.checked_add(a * a).ok_or(ConversionError::Range)?;
            yy = yy.checked_add(b * b).ok_or(ConversionError::Range)?;
            xy += a * b;
        }
    }
    normalized(xy, xx, yy)
}

/// Fenwick tree prefix count for positions strictly below end.
const fn prefix(tree: &[usize], mut end: usize) -> usize {
    let mut count = 0;
    while end != 0 {
        #[expect(
            clippy::indexing_slicing,
            reason = "the initial end is at most the row count"
        )]
        {
            count += tree[end - 1];
        }
        end &= end - 1;
    }
    count
}

/// Kendall's τ-b. Divide concordant minus discordant pairs by the geometric
/// mean of the count of pairs unequal in x and the count unequal in y.
/// A pair tied in both columns contributes to neither count.
///
/// # Errors
///
/// Empty or unequal lengths give [`ConversionError::Invalid`], a nonfinite
/// value gives [`ConversionError::NonFinite`] and a constant column gives
/// [`ConversionError::DivisionByZero`]. Returns [`ConversionError::Range`]
/// if scratch allocation fails.
pub fn kendall_tau_b<X: Observation, Y: Observation>(
    x: &[X],
    y: &[Y],
) -> Result<QuadraticSurd, ConversionError> {
    let (rows, yy) = ranked(x, y)?;
    let mut tree = Vec::new();
    tree.try_reserve_exact(rows.len())
        .map_err(|_| ConversionError::Range)?;
    tree.resize(rows.len(), 0usize);
    let (mut xx, mut xy, mut seen) = (0i128, 0i128, 0i128);
    for group in rows.chunk_by(|a, b| a.x == b.x) {
        // Only smaller x values are in the tree. With n <= isize::MAX,
        // the total number of pairs fits in i128.
        xx += seen * group.len() as i128;
        for row in group {
            // Halving puts the index inside its original y tie block,
            // preserving strict order between distinct blocks.
            let j = row.rank / 2;
            let less = prefix(&tree, j) as i128;
            let greater = seen - prefix(&tree, j + 1) as i128;
            xy += less - greater;
        }
        seen += group.len() as i128;
        for row in group {
            let mut j = row.rank / 2;
            while let Some(count) = tree.get_mut(j) {
                *count += 1;
                j |= j + 1;
            }
        }
    }
    normalized(xy, xx, yy)
}
