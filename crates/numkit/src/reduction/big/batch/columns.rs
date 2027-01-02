//! Exact shared decimal columns for close-scale products of promoted coefficients.
//!
//! Align each product to the finest exponent. A multiple of 19 shifts its
//! starting column. For the remaining places, scale one factor into ordinary
//! radix-B words before multiplying. Each diagonal then contains at most
//! `MAX_WORDS` pairs per product, even if alignment adds a word to one factor.

use alloc::vec::Vec;

use super::super::sum_zero;
use crate::{
    Coeff, Decimal, DecimalUint, Rounding, Small,
    coeff::{column_split, scale_words},
};

/// Widened decimal radix.
const B: u128 = DecimalUint::RADIX as u128;
/// Minimum number of promoted, nonzero products to amortize preflight.
const MIN_PRODUCTS: usize = 16;
/// Largest operand width in the dispatch region.
const MAX_WORDS: usize = 14;
/// Maximum spread of stored product exponents, including zero products.
const MAX_SPREAD: u64 = 57;
/// Allow an extra word for scaling one factor before multiplying.
const MAX_COLUMNS: usize = 2 * MAX_WORDS + MAX_SPREAD as usize / 19;
/// Bound on the number of limb pairs entering a single column.
const MAX_BUDGET: u128 = 1 << 60;

/// Signed column represented modulo 2^192.
#[derive(Clone, Copy)]
struct Column {
    /// Low 128 bits of the sum of limb products.
    low: u128,
    /// High word tracks carries and borrows from that sum.
    high: u64,
}

impl Column {
    /// Empty column.
    const ZERO: Self = Self { low: 0, high: 0 };

    /// Multiply the initial carry by one word to construct the column bias.
    const fn bias(carry: u128) -> Self {
        let digit = B - 1;
        let low = (carry as u64 as u128) * digit;
        let high = (carry >> 64) * digit + (low >> 64);
        Self {
            low: (low as u64 as u128) | (high << 64),
            high: (high >> 64) as u64,
        }
    }

    /// Accumulate a signed limb pair without normalizing the column.
    #[inline(always)]
    const fn add<const NEG: bool>(&mut self, product: u128) {
        if NEG {
            let (low, borrow) = self.low.overflowing_sub(product);
            self.low = low;
            self.high = self.high.wrapping_sub(borrow as u64);
        } else {
            let (low, carry) = self.low.overflowing_add(product);
            self.low = low;
            self.high = self.high.wrapping_add(carry as u64);
        }
    }

    /// Add the constant bias and incoming carry, then normalize in radix B.
    const fn normalize(mut self, bias: Self, carry: u128) -> (u128, u64) {
        self.add::<false>(bias.low);
        self.high = self.high.wrapping_add(bias.high);
        self.add::<false>(carry);
        debug_assert!(self.high < 1 << 61);
        column_split(self.high, self.low)
    }
}

/// Validated dense window and its rounding metadata.
struct Window {
    /// Finest stored exponent of any product.
    exponent: i64,
    /// Active raw column count, including shifts and possible alignment carry.
    columns: usize,
    /// Sign mask of all products, including zeros.
    signs: u8,
    /// Bias carry M = K × B for the checked diagonal bound K.
    carry: u128,
}

/// Reject unsupported shapes and verify the carry bound before multiplying.
fn preflight(x: &[Decimal], y: &[Decimal]) -> Option<Window> {
    let pairs = x.len().min(y.len());
    let budget = (pairs as u128) * (MAX_WORDS as u128);
    if pairs < MIN_PRODUCTS || budget > MAX_BUDGET {
        return None;
    }

    let (mut low, mut high) = (i64::MAX, i64::MIN);
    let (mut width, mut nonzero, mut signs) = (0, 0, 0);
    for (a, b) in x.iter().zip(y) {
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        let exp = a.exp + b.exp;
        low = low.min(exp);
        high = high.max(exp);
        if high.abs_diff(low) > MAX_SPREAD {
            return None;
        }
        signs |= if a.neg ^ b.neg { 2 } else { 1 };
        if a.is_zero() || b.is_zero() {
            continue;
        }
        let (Coeff::Large(a), Coeff::Large(b)) = (&a.coeff, &b.coeff) else {
            return None;
        };
        if a.len().max(b.len()) > MAX_WORDS {
            return None;
        }
        nonzero += 1;
        width = width.max(a.len() + b.len());
    }
    (nonzero >= MIN_PRODUCTS).then_some(Window {
        exponent: low,
        columns: width + high.abs_diff(low) as usize / 19,
        signs,
        carry: budget * B,
    })
}

/// Add the complete schoolbook product, leaving signed columns unnormalized.
fn accumulate<const NEG: bool>(columns: &mut [Column], a: &[u64], b: &[u64]) {
    for (offset, &row) in a.iter().enumerate() {
        let (row_columns, _) = columns.split_at_mut(offset).1.split_at_mut(b.len());
        for (column, &digit) in row_columns.iter_mut().zip(b) {
            column.add::<NEG>(u128::from(row) * u128::from(digit));
        }
    }
}

/// Materialize the exact signed sum with one carry pass.
fn finish(columns: &[Column], window: Window, mode: Rounding) -> Decimal {
    // With K = carry/B, every raw column c satisfies |c| ≤ K(B−1)².
    // For incoming u in [0, 2M], z = c + M(B−1) + u is nonnegative and
    // less than 2KB². Thus z/B ≤ 2M and induction bounds every carry.
    // Since K ≤ 2^60 and B < 2^64, z < 2^189. This both recovers z
    // from the modular sum and bounds column_split's high word below 2^61.
    let bias = Column::bias(window.carry);
    let mut carry = window.carry;
    let mut words = Vec::with_capacity(columns.len() + 2);
    for &column in columns {
        let (next, digit) = column.normalize(bias, carry);
        words.push(digit);
        carry = next;
    }

    // M + Σ M(B−1)B^d = MB^L across L columns. Subtract M from the
    // final carry to remove the bias. If negative, negate the low words
    // modulo B^L and subtract their borrow from the high magnitude.
    let neg = carry < window.carry;
    let mut high = carry.abs_diff(window.carry);
    if neg {
        let mut borrow = false;
        for word in &mut words {
            let sub = *word + u64::from(borrow);
            borrow = sub != 0;
            *word = if borrow { DecimalUint::RADIX - sub } else { 0 };
        }
        high -= u128::from(borrow);
    }
    words.push((high % B) as u64);
    words.push((high / B) as u64);
    let coeff = Coeff::pack(words);
    if coeff == Small(0) {
        sum_zero(window.signs, window.exponent, mode)
    } else {
        Decimal::raw(neg, coeff, window.exponent)
    }
}

/// Return an exact sum at the preferred exponent or defer to the sparse dot.
pub(super) fn try_dot(x: &[Decimal], y: &[Decimal], mode: Rounding) -> Option<Decimal> {
    let window = preflight(x, y)?;
    Some(dot(x, y, window, mode))
}

/// Replay only a validated window, keeping the workspace off the fallback path.
#[inline(never)]
fn dot(x: &[Decimal], y: &[Decimal], window: Window, mode: Rounding) -> Decimal {
    let mut workspace = [Column::ZERO; MAX_COLUMNS];
    let (columns, _) = workspace.split_at_mut(window.columns);
    let mut scaled = [0; MAX_WORDS + 1];
    for (a, b) in x.iter().zip(y) {
        // Preflight already rejected every nonzero pair without promoted factors.
        let (Coeff::Large(left), Coeff::Large(right)) = (&a.coeff, &b.coeff) else {
            continue;
        };
        let gap = (a.exp + b.exp - window.exponent) as usize;
        let placed = columns.split_at_mut(gap / 19).1;
        let (short, long) = if left.len() <= right.len() {
            (left.as_slice(), right.as_slice())
        } else {
            (right.as_slice(), left.as_slice())
        };
        let places = gap % 19;
        let short = if places == 0 {
            short
        } else {
            let (out, _) = scaled.split_at_mut(short.len() + 1);
            scale_words(short, places, out);
            out
        };
        if a.neg ^ b.neg {
            accumulate::<true>(placed, short, long);
        } else {
            accumulate::<false>(placed, short, long);
        }
    }
    finish(columns, window, mode)
}

#[cfg(test)]
mod tests;
