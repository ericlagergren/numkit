//! Fixed-storage sums and dot products of bounded fractions.

use super::{Expression, Parts, U1024, Wide};
use crate::{
    ConversionError::{self, Range},
    Rational256,
    bounded::{Value, digits, div_small},
};

/// An exact running sum of bounded fractions and products, without allocation.
///
/// The default state holds a reduced numerator magnitude of up to 511 bits
/// and a positive denominator of up to 512 bits. A single product of two
/// bounded fractions always fits. Sums, products and merges reduce the
/// complete expression before checking the stored limits. A failing update
/// leaves the accumulator unchanged. Intermediate sums can exceed the limits
/// even when the final sum fits, so order can affect success.
///
/// Use `from_rational_sum_round` on the decimal destination to round once
/// without first narrowing to [`Rational256`].
///
/// ```
/// use numkit::{BoundedRationalSum, Fixed64, Rational32, Rational64, Rounding};
/// let mut sum = BoundedRationalSum::new();
/// sum.push(Rational32::new(1, 6)?)?;
/// sum.add_product(Rational64::new(2, 3)?, Rational32::new(1, 2)?)?;
/// let (cents, flags) = Fixed64::<2>::from_rational_sum_round(&sum, Rounding::HalfEven)?;
/// assert_eq!(cents, Fixed64::from_raw(50));
/// assert!(flags.is_empty());
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BoundedRationalSum {
    /// Magnitude of the reduced numerator.
    n: Wide,
    /// Positive reduced denominator.
    d: Wide,
    /// Sign of a nonzero numerator.
    neg: bool,
    /// Stored numerator magnitude limit.
    numerator_bits: u16,
    /// Stored denominator limit.
    denominator_bits: u16,
}

impl Default for BoundedRationalSum {
    fn default() -> Self {
        Self::new()
    }
}

impl BoundedRationalSum {
    /// Start at zero with the full component limits.
    pub const fn new() -> Self {
        Self {
            n: Wide::ZERO,
            d: Wide::ONE,
            neg: false,
            numerator_bits: 511,
            denominator_bits: 512,
        }
    }

    /// Start at zero with smaller limits on reduced components. The
    /// fixed 1,024-bit arithmetic workspace is independent of these limits.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for a numerator limit outside
    /// 1..=511 or a denominator limit outside 1..=512.
    pub const fn with_limits(
        numerator_bits: u16,
        denominator_bits: u16,
    ) -> Result<Self, ConversionError> {
        if numerator_bits == 0
            || numerator_bits > 511
            || denominator_bits == 0
            || denominator_bits > 512
        {
            return Err(Range);
        }
        Ok(Self {
            numerator_bits,
            denominator_bits,
            ..Self::new()
        })
    }

    /// Reset to zero, retaining both limits.
    pub const fn clear(&mut self) {
        self.n = Wide::ZERO;
        self.d = Wide::ONE;
        self.neg = false;
    }

    /// The widened pair may only be used for checked narrowing or
    /// the double-width cross products below.
    const fn parts(&self) -> Parts {
        Parts {
            n: self.n,
            d: self.d,
            neg: self.neg,
        }
    }

    /// Return the exact result as a bounded fraction without consuming it.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the stored fraction exceeds
    /// the signed numerator or unsigned denominator range of [`Rational256`].
    pub const fn value(&self) -> Result<Rational256, ConversionError> {
        Rational256::fit(self.parts())
    }

    /// Each numerator is less than 2^511 in magnitude and each denominator
    /// is less than 2^512. Both cross products are below 2^1023, so even
    /// their sum fits the 1,024-bit workspace. Only commit after reduction.
    fn accumulate(&mut self, term: Parts) -> Result<(), ConversionError> {
        let (next, _) = Expression::sum(self.parts(), term, false).finish(None)?;
        if next.n.bit_len() > usize::from(self.numerator_bits)
            || next.d.bit_len() > usize::from(self.denominator_bits)
        {
            return Err(Range);
        }
        self.n = next.n;
        self.d = next.d;
        self.neg = next.neg;
        Ok(())
    }

    /// Add a term from any bounded rational width.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the reduced sum exceeds a limit.
    pub fn push(&mut self, term: impl Into<Rational256>) -> Result<(), ConversionError> {
        self.accumulate(term.into().parts())
    }

    /// Add an exact product, allowing different widths for the two factors.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the reduced sum exceeds a limit.
    pub fn add_product(
        &mut self,
        a: impl Into<Rational256>,
        b: impl Into<Rational256>,
    ) -> Result<(), ConversionError> {
        self.accumulate(a.into().product_parts(b.into(), false))
    }

    /// Merge a partition using the receiving accumulator's limits.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the reduced sum exceeds a limit.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        self.accumulate(other.parts())
    }

    /// Truncate to 78 significant digits with a sticky remainder. Every
    /// destination keeps at most 77. The scaled dividend has at most
    /// 78 + digits(d) ≤ 233 digits and fits in 1,024 bits. When scaling
    /// the divisor instead, its length is digits(n) − 78.
    pub(crate) fn quotient(&self) -> Result<Value, ConversionError> {
        if self.n == Wide::ZERO {
            return Ok(Value::new(false, Wide::ZERO, 0));
        }
        let mut e = digits(self.n) - digits(self.d) - 78;
        let scale = U1024::from(10).pow(U1024::from(e.unsigned_abs()));
        let mut n = U1024::from(self.n);
        let mut d = U1024::from(self.d);
        if e < 0 {
            n *= scale;
        } else {
            d *= scale;
        }
        let (q, r) = n.div_rem(d);
        let mut m = Wide::checked_from_limbs_slice(q.as_limbs()).ok_or(Range)?;
        let mut tail = r != U1024::ZERO;
        if digits(m) > 78 {
            let (q, rem) = div_small(m, 10);
            m = q;
            e += 1;
            tail |= rem != 0;
        }
        // A terminating quotient prefers a decimal exponent as close
        // to zero as possible. Keep the integer zeros already present.
        while !tail && e < 0 {
            let (q, rem) = div_small(m, 10);
            if rem != 0 {
                break;
            }
            m = q;
            e += 1;
        }
        Ok(Value {
            m,
            e,
            neg: self.neg,
            tail,
        })
    }
}
