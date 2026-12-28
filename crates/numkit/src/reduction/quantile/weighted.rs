//! In-place selection over frequency counts, without expanding the sample.

use super::{QuantileMethod, Rounded, Selection};
#[cfg(feature = "alloc")]
use crate::{Context, Decimal};
use crate::{ConversionError, InterchangeContext, NumClassify, Rounding};

/// Sample quantiles with integer frequencies. Each `(x, count)` represents
/// `count` copies of `x`. All values must be finite. After validation, rows
/// with count zero contribute no observations. The sum of counts must be
/// in `1..=u64::MAX`.
///
/// The method and probability apply to the repeated sample just as in
/// [`crate::NumQuantileMethods`]. Scaling every count can change a
/// quantile. Selection takes linear time in the number of pairs and may
/// reorder pairs. Bounded formats need no heap allocation.
///
/// ```
/// use numkit::{Fixed64, QuantileMethod};
/// type F = Fixed64<0>;
/// // The sample is 10, 10, 10, 30.
/// let mut rows = [(F::from_raw(30), 1), (F::from_raw(10), 3)];
/// assert_eq!(F::weighted_quantile(&mut rows, 3, 4, QuantileMethod::Type1)?.raw(), 10);
/// assert_eq!(F::weighted_quantile(&mut rows, 3, 4, QuantileMethod::Type7)?.raw(), 15);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
pub trait NumWeightedQuantile: Sized {
    /// Frequency-weighted quantile at n/d with ties to even.
    ///
    /// # Errors
    ///
    /// Before reordering, rejects zero total count or an invalid probability
    /// with [`ConversionError::Invalid`], nonfinite values with
    /// [`ConversionError::NonFinite`] and count overflow with
    /// [`ConversionError::Range`]. Arithmetic errors, including excessive
    /// decimal expansion, can leave the pairs reordered.
    fn try_weighted_quantile(
        xs: &mut [(Self, u64)],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<Self, ConversionError> {
        Ok(Self::try_weighted_quantile_round(xs, n, d, method, Rounding::HalfEven)?.0)
    }

    /// Frequency-weighted quantile with explicit rounding and final flags.
    ///
    /// # Errors
    ///
    /// See [Self::try_weighted_quantile].
    fn try_weighted_quantile_round(
        xs: &mut [(Self, u64)],
        n: u64,
        d: u64,
        method: QuantileMethod,
        mode: Rounding,
    ) -> Rounded<Self>;

    /// Require the quantile to be exactly representable.
    ///
    /// # Errors
    ///
    /// As for [Self::try_weighted_quantile]. Also rejects inexact results.
    fn try_weighted_quantile_exact(
        xs: &mut [(Self, u64)],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<Self, ConversionError>;
}

/// Find the row containing this zero-based rank and whether it also
/// contains the next rank. Each partition halves the number of rows
/// regardless of their counts. The sum of all visited lengths is at
/// most twice the input length. The target always lies in the active
/// slice, whose total count has already been checked.
fn locate<T: NumClassify>(mut xs: &mut [(T, u64)], mut rank: u64) -> (usize, bool) {
    let mut start = 0;
    loop {
        let mid = xs.len() / 2;
        let (left, pivot, right) = xs.select_nth_unstable_by(mid, |a, b| a.0.total_cmp(&b.0));
        let before = left.iter().map(|row| row.1).sum::<u64>();
        if rank < before {
            xs = left;
        } else if rank < before + pivot.1 {
            return (start + mid, rank + 1 < before + pivot.1);
        } else {
            rank -= before + pivot.1;
            start += mid + 1;
            xs = right;
        }
    }
}

/// Check the entire input before partitioning. A fractional rank must
/// use the interpolation path even when both ranks fall in one row.
pub(super) fn select_weighted<T: NumClassify>(
    xs: &mut [(T, u64)],
    n: u64,
    d: u64,
    method: QuantileMethod,
) -> Result<Selection<'_, T>, ConversionError> {
    if d == 0 || n > d {
        return Err(ConversionError::Invalid);
    }
    let mut total = 0u64;
    for (x, count) in xs.iter() {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        total = total.checked_add(*count).ok_or(ConversionError::Range)?;
    }
    if total == 0 {
        return Err(ConversionError::Invalid);
    }
    let (rank, r, divisor) = method.rank(total, n, d);
    let (index, repeated) = locate(xs, rank);
    let Some([(a, _), rest @ ..]) = xs.get(index..) else {
        return Err(ConversionError::Invalid);
    };
    if r == 0 {
        return Ok(Selection::At(a));
    }
    let b = if repeated {
        a
    } else {
        // All earlier partitions also place their larger values to the
        // right, so the successor is the minimum of the entire suffix.
        rest.iter()
            .filter_map(|(x, count)| (*count != 0).then_some(x))
            .min_by(|x, y| x.total_cmp(y))
            .ok_or(ConversionError::Invalid)?
    };
    Ok(Selection::between(a, b, r, divisor))
}

impl InterchangeContext {
    /// Select from value-frequency pairs and record final conditions.
    ///
    /// # Errors
    ///
    /// See [NumWeightedQuantile::try_weighted_quantile].
    pub fn weighted_quantile<T: crate::DecimalInterchange + NumWeightedQuantile>(
        &mut self,
        xs: &mut [(T, u64)],
        n: u64,
        d: u64,
        method: QuantileMethod,
    ) -> Result<T, ConversionError> {
        Ok(self.record(T::try_weighted_quantile_round(
            xs,
            n,
            d,
            method,
            self.rounding,
        )?))
    }
}

/// Both radices interpolate with a single context rounding.
#[cfg(feature = "alloc")]
macro_rules! arbitrary {
    ($cx:ident,$ty:ident) => {
        impl $cx {
            /// Apply this context once to the quantile of value-frequency pairs.
            ///
            /// # Errors
            ///
            /// See [NumWeightedQuantile::try_weighted_quantile]. Exact contexts
            /// also reject nonterminating quotients.
            pub fn weighted_quantile(
                &mut self,
                xs: &mut [($ty, u64)],
                n: u64,
                d: u64,
                method: QuantileMethod,
            ) -> Result<$ty, ConversionError> {
                self.finish_quantile(select_weighted(xs, n, d, method)?)
            }
        }

        impl NumWeightedQuantile for $ty {
            fn try_weighted_quantile_round(
                xs: &mut [(Self, u64)],
                n: u64,
                d: u64,
                method: QuantileMethod,
                mode: Rounding,
            ) -> Rounded<Self> {
                let mut cx = $cx::DEFAULT.with_rounding(mode);
                Ok((cx.weighted_quantile(xs, n, d, method)?, cx.status()))
            }

            fn try_weighted_quantile_exact(
                xs: &mut [(Self, u64)],
                n: u64,
                d: u64,
                method: QuantileMethod,
            ) -> Result<Self, ConversionError> {
                let mut cx = $cx::UNLIMITED;
                cx.weighted_quantile(xs, n, d, method)
            }
        }
    };
}
#[cfg(feature = "alloc")]
use crate::binary::{Context as Binary, Float};
#[cfg(feature = "alloc")]
arbitrary!(Context, Decimal);
#[cfg(feature = "alloc")]
arbitrary!(Binary, Float);
