//! Single-rounded dot products of replayable slices.

use core::cmp::Ordering;

use super::{stream::DecimalDot, sum_zero};
use crate::{Context, ConversionError, Decimal, Rounding, limbs};

mod columns;
#[cfg(test)]
mod tests;

impl DecimalDot {
    /// Accumulate the pairs of the two slices in zip order and round once.
    ///
    /// # Errors
    /// Returns the same input errors as [`Self::add_product`].
    pub(crate) fn round_slices(
        x: &[Decimal],
        y: &[Decimal],
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        if let Some((neg, magnitude, exp)) = inline_dot(x, y, cx.rounding) {
            return Ok(cx.finish_dot_limbs(neg, magnitude, exp));
        }
        if let Some(sum) = columns::try_dot(x, y, cx.rounding) {
            return Ok(cx.finish(sum, false));
        }
        let mut dot = Self::new();
        for (a, b) in x.iter().zip(y) {
            dot.add_product(a, b)?;
        }
        Ok(dot.finish_round(cx))
    }
}

/// Sum inline products with exponents spanning at most 19 decimal places.
/// Each bank stays below 2^64 × 2^256 × 10^19 < 2^384, including when
/// a finer term rescales the preceding sum. Zeros contribute their sign
/// and exponent, so the result also preserves the preferred quantum.
fn inline_dot(x: &[Decimal], y: &[Decimal], mode: Rounding) -> Option<limbs::Term<6>> {
    if x.len().min(y.len()) < 2 {
        return None;
    }
    let mut sums = [[0; 6]; 2];
    let mut signs = 0;
    let mut low = x.first()?.exp + y.first()?.exp;
    let mut high = low;
    for (a, b) in x.iter().zip(y) {
        let (left, right) = (a.mantissa()?, b.mantissa()?);
        let e = a.exp + b.exp;
        let neg = a.neg ^ b.neg;
        signs |= if neg { 2 } else { 1 };

        let mut factor = 1;
        if e != low {
            let gap = usize::try_from(e.abs_diff(low)).ok()?;
            let ten = *limbs::TEN.get(gap)?;
            if e < low {
                if high.abs_diff(e) >= limbs::TEN.len() as u64 {
                    return None;
                }
                for sum in &mut sums {
                    let carry;
                    (*sum, carry) = limbs::scale(*sum, ten, 0);
                    debug_assert_eq!(carry, 0);
                }
                low = e;
            } else {
                high = high.max(e);
                factor = ten;
            }
        }

        let (lo, hi) = limbs::mul(
            [left as u64, (left >> 64) as u64],
            [right as u64, (right >> 64) as u64],
        );
        let ([a, b], [c, d]) = (lo, hi);
        let product = [a, b, c, d];
        let (product, top) = if factor == 1 {
            (product, 0)
        } else {
            limbs::scale(product, factor, 0)
        };
        let [a, b, c, d] = product;
        let [positive, negative] = &mut sums;
        let sum = if neg { negative } else { positive };
        let carry;
        (*sum, carry) = limbs::add(*sum, [a, b, c, d, top, 0], false);
        debug_assert!(!carry);
    }
    let [positive, negative] = sums;
    let (larger, smaller, neg) = match positive.iter().rev().cmp(negative.iter().rev()) {
        Ordering::Equal => return Some((sum_zero(signs, low, mode).neg, [0; 6], low)),
        Ordering::Greater => (positive, negative, false),
        Ordering::Less => (negative, positive, true),
    };
    let (difference, borrow) = limbs::sub(larger, smaller, false);
    debug_assert!(!borrow);
    Some((neg, difference, low))
}
