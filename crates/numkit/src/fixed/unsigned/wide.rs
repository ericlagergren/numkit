//! Full-width unsigned storage and destination checks.

use core::fmt;

use crate::{
    Bits256, ConversionError, Rounding,
    bounded::{Value, digits, last_digit, scale_256},
    interchange::Fields,
    limbs, literal,
};
#[cfg(feature = "alloc")]
use crate::{Decimal, bounded::Wide};

/// An unsigned 256-bit coefficient multiplied by `10^(-S)`.
///
/// This prototype uses all four words as magnitude. Negative nonzero
/// inputs are rejected before rounding. Ordinary conversions map negative
/// zero to zero. [Quantum-preserving parsing](Self::parse_quantum) rejects it.
///
/// Distribute a reserve in proportion to a share count. The product needs
/// 512 bits, but the payout fits the original balance scale.
///
/// ```
/// use numkit::{ConversionError, Rounding, UFixed256};
/// type Balance = UFixed256<18>;
/// type Shares = UFixed256<0>;
/// let amount = Balance::MAX;
/// let total = Shares::MAX;
/// let held = total.checked_sub(Shares::from_u128(1))?;
/// let payout: Balance = amount.checked_mul_div_to(held, total, Rounding::Down)?;
/// assert_eq!(amount.checked_sub(payout)?, Balance::from_u128(1));
/// # Ok::<(), ConversionError>(())
/// ```
#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct UFixed256<const S: i16>(Bits256);

impl<const S: i16> UFixed256<S> {
    /// Number of decimal places. A negative scale counts places left of the point.
    pub const SCALE: i16 = S;
    /// Zero at this scale.
    pub const ZERO: Self = Self(Bits256::ZERO);
    /// Smallest value at this scale.
    pub const MIN: Self = Self::ZERO;
    /// Largest value at this scale, with every coefficient bit set.
    pub const MAX: Self = Self(Bits256::MAX);

    /// Store a scaled coefficient, least significant word first.
    pub const fn from_raw(words: [u64; 4]) -> Self {
        Self(Bits256::from_limbs(words))
    }

    /// Four unsigned words in units of `10^(-S)`, least significant first.
    pub const fn raw(self) -> [u64; 4] {
        self.0.into_limbs()
    }

    /// Zero-extend a scaled coefficient. Use `TryFrom` for a mathematical integer.
    pub const fn from_u128(coefficient: u128) -> Self {
        Self::from_raw([coefficient as u64, (coefficient >> 64) as u64, 0, 0])
    }

    /// Preserve the top bit when converting to another format.
    pub(crate) const fn fields(self) -> Fields {
        Fields::new(false, self.0, -(S as i64))
    }

    /// The parser and Decimal path retain at least one explicit guard digit
    /// below this scale whenever a discarded tail can affect rounding.
    pub(crate) const fn fit(v: Value, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if v.exact_zero() {
            return Ok(Self::ZERO);
        }
        if v.neg || v.e > 77 - S as i64 {
            return Err(ConversionError::Range);
        }
        let places = (-(S as i64)).saturating_sub(v.e);
        let (mut q, lost, half) = v.cut(places);
        if places < 0 {
            if digits(q) - places > 78 {
                return Err(ConversionError::Range);
            }
            q = scale_256(q, (-places) as u32);
        }
        let [a, b, c, d, 0, 0, 0, 0] = q.into_limbs() else {
            return Err(ConversionError::Range);
        };
        let z = Self::from_raw([a, b, c, d]);
        if lost {
            let Some(mode) = mode else {
                return Err(ConversionError::Inexact);
            };
            if mode.increment(false, last_digit(q), half) {
                return z.checked_add(Self::from_u128(1));
            }
        }
        Ok(z)
    }

    #[cfg(feature = "alloc")]
    /// Keep at most 78 coefficient digits plus one guard and a sticky bit.
    pub(super) fn from_decimal(
        x: &Decimal,
        mode: Option<Rounding>,
    ) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if x.is_zero() {
            return Ok(Self::ZERO);
        }
        if x.is_sign_negative() || x.adjusted() > 77 - i64::from(S) {
            return Err(ConversionError::Range);
        }
        let cut = (x.scale() - i64::from(S) - 1).max(0);
        let (words, tail) = x.coeff.binary_prefix(cut);
        let m = Wide::from_limbs(words.ok_or(ConversionError::Range)?);
        let mut v = Value::new(false, m, x.exp + cut);
        v.tail = tail;
        Self::fit(v, mode)
    }

    /// Add two coefficients exactly.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on overflow.
    pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
        match limbs::add(self.raw(), rhs.raw(), false) {
            (words, false) => Ok(Self::from_raw(words)),
            _ => Err(ConversionError::Range),
        }
    }

    /// Subtract two coefficients exactly.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the result would be negative.
    pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
        match limbs::sub(self.raw(), rhs.raw(), false) {
            (words, false) => Ok(Self::from_raw(words)),
            _ => Err(ConversionError::Range),
        }
    }

    /// Exact remainder of truncating division at this scale.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a zero divisor.
    pub const fn checked_rem(self, rhs: Self) -> Result<Self, ConversionError> {
        self.const_rem(rhs)
    }
}

impl<const S: i16> fmt::Display for UFixed256<S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        literal::finite(self.mixed_term(), f, true)
    }
}

#[cfg(feature = "alloc")]
impl<const S: i16> From<UFixed256<S>> for Decimal {
    fn from(x: UFixed256<S>) -> Self {
        Self::raw(false, crate::coeff::leaf(&x.raw()), -i64::from(S))
    }
}
