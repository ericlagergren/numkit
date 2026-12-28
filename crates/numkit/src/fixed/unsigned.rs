//! Unsigned decimal storage. Reuse the exact wide kernels and check the
//! destination width only after rounding. No coefficient passes through i128.

use core::{fmt, str::FromStr};

use super::{kernel::ratio, products::product};
use crate::{
    Conversion, ConversionError, Rounding, binary, bounded::Value, interchange::Decoded, literal,
};
#[cfg(feature = "alloc")]
use crate::{Decimal, Small};

mod wide;
pub use wide::UFixed256;

/// Define checked fixed-scale operations for an unsigned native word.
macro_rules! unsigned {
    ($(#[$doc:meta])* $name:ident, $word:ty) => {
        $(#[$doc])*
        ///
        /// This prototype supports checked arithmetic, parsing, formatting and
        /// [decimal conversion](crate::DecimalConvert) using only `core`.
        /// Negative nonzero inputs are rejected even if rounding would produce
        /// zero. Negative zero becomes zero unless parsing with
        /// [`Self::parse_quantum`]. A positive fraction of one unit can round
        /// to zero. Exact conversions report [`ConversionError::Inexact`] for
        /// lost digits.
        #[repr(transparent)]
        #[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
        pub struct $name<const S: i16>($word);

        impl<const S: i16> $name<S> {
            /// Number of decimal places. A negative scale counts places left of the point.
            pub const SCALE: i16 = S;
            /// Zero at this scale.
            pub const ZERO: Self = Self(0);
            /// Smallest value at this scale.
            pub const MIN: Self = Self::ZERO;
            /// Largest value at this scale, with every coefficient bit set.
            pub const MAX: Self = Self(<$word>::MAX);

            /// Store an already scaled coefficient without rounding.
            pub const fn from_raw(coefficient: $word) -> Self {
                Self(coefficient)
            }

            /// Unsigned coefficient in units of `10^(-S)`.
            pub const fn raw(self) -> $word {
                self.0
            }

            /// Preserve the entire magnitude when converting to another format.
            pub(crate) const fn fields(self) -> Decoded {
                Decoded::finite(false, self.0 as u128, -(S as i64))
            }

            /// Narrow only after rounding, including any carry into a new bit.
            const fn narrow(n: u128) -> Result<Self, ConversionError> {
                let word = n as $word;
                if word as u128 == n {
                    Ok(Self(word))
                } else {
                    Err(ConversionError::Range)
                }
            }

            /// Check the input sign before any digits are discarded.
            pub(crate) const fn fit(v: Value, mode: Option<Rounding>) -> Result<Self, ConversionError> {
                if v.neg && !v.exact_zero() {
                    return Err(ConversionError::Range);
                }
                match v.scaled(S as i32, mode) {
                    Ok(n) => Self::narrow(n),
                    Err(e) => Err(e),
                }
            }

            #[cfg(feature = "alloc")]
            /// Apply the same sign policy to arbitrary-precision input.
            fn from_decimal(x: &Decimal, mode: Option<Rounding>) -> Result<Self, ConversionError> {
                if x.is_finite() && x.is_sign_negative() && !x.is_zero() {
                    return Err(ConversionError::Range);
                }
                Self::narrow(super::rescale(x, i32::from(S), mode)?)
            }

            /// Add values of the same scale exactly.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow.
            pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
                match self.0.checked_add(rhs.0) {
                    Some(n) => Ok(Self(n)),
                    None => Err(ConversionError::Range),
                }
            }

            /// Subtract values of the same scale exactly.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the result would be negative.
            pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
                match self.0.checked_sub(rhs.0) {
                    Some(n) => Ok(Self(n)),
                    None => Err(ConversionError::Range),
                }
            }

            /// Exact remainder of truncating division at this scale.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor.
            pub const fn checked_rem(self, rhs: Self) -> Result<Self, ConversionError> {
                match self.0.checked_rem(rhs.0) {
                    Some(n) => Ok(Self(n)),
                    None => Err(ConversionError::DivisionByZero),
                }
            }
        }

        impl<const S: i16> fmt::Display for $name<S> {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                literal::display(self.fields(), f, true)
            }
        }

        #[cfg(feature = "alloc")]
        impl<const S: i16> From<$name<S>> for Decimal {
            fn from(x: $name<S>) -> Self {
                Decimal::raw(false, Small(x.raw() as u128), -i64::from(S))
            }
        }

        operations!($name);
    };
}

/// All coefficient widths use the same product, ratio and conversion paths.
macro_rules! operations {
    ($name:ident) => {
        impl<const S: i16> $name<S> {
            /// Exact operand for the mixed-scale arithmetic kernels.
            pub(super) const fn mixed_term(self) -> Value {
                self.fields().wide()
            }

            /// Finite view for the shared quantum-preserving parser.
            pub(crate) const fn finite_value(self) -> Option<Value> {
                Some(self.mixed_term())
            }

            /// Convert a mathematical integer, applying the destination scale.
            pub(crate) const fn from_integer(n: Decoded) -> Result<Self, ConversionError> {
                Self::fit(n.wide(), None)
            }

            /// Round to the nearest binary32 value, breaking ties to even.
            pub const fn to_f32(&self) -> Conversion<f32> {
                let v = self.mixed_term();
                binary::signed32(false, binary::F32.bounded(v.m, v.e))
            }

            /// Round to the nearest binary64 value, breaking ties to even.
            pub const fn to_f64(&self) -> Conversion<f64> {
                let v = self.mixed_term();
                binary::signed64(false, binary::F64.bounded(v.m, v.e))
            }

            #[cfg(feature = "alloc")]
            /// Round an arbitrary-precision decimal once to this scale.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite or negative nonzero inputs and overflow.
            pub fn round_from(x: &Decimal, mode: Rounding) -> Result<Self, ConversionError> {
                Self::from_decimal(x, Some(mode))
            }

            /// Apply a new scale directly to the original coefficient.
            pub(super) const fn moved<const OUT: i16>(
                self,
                mode: Option<Rounding>,
            ) -> Result<$name<OUT>, ConversionError> {
                $name::fit(self.mixed_term(), mode)
            }

            /// Round the exact product to this scale.
            ///
            /// # Errors
            ///
            /// Rejects overflow of the rounded coefficient.
            pub const fn checked_mul(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_mul_to(rhs, mode)
            }

            /// Round the full product once at the output scale.
            ///
            /// # Errors
            ///
            /// Rejects overflow of the rounded coefficient.
            pub const fn checked_mul_to<const B: i16, const OUT: i16>(
                self,
                rhs: $name<B>,
                mode: Rounding,
            ) -> Result<$name<OUT>, ConversionError> {
                $name::fit(product(self.mixed_term(), rhs.mixed_term()), Some(mode))
            }

            /// Divide and round to this scale.
            ///
            /// # Errors
            ///
            /// Rejects a zero divisor or overflow.
            pub const fn checked_div(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_div_to(rhs, mode)
            }

            /// Divide and round once at the output scale.
            ///
            /// # Errors
            ///
            /// Rejects a zero divisor or overflow of the rounded coefficient.
            pub const fn checked_div_to<const B: i16, const OUT: i16>(
                self,
                rhs: $name<B>,
                mode: Rounding,
            ) -> Result<$name<OUT>, ConversionError> {
                match ratio(self.mixed_term(), rhs.mixed_term(), OUT as i32, Some(mode)) {
                    Ok(q) => $name::fit(q, None),
                    Err(e) => Err(e),
                }
            }
        }

        impl<const S: i16> FromStr for $name<S> {
            type Err = ConversionError;

            fn from_str(s: &str) -> Result<Self, ConversionError> {
                Self::parse_exact(s)
            }
        }

        #[cfg(feature = "alloc")]
        impl<const S: i16> TryFrom<&Decimal> for $name<S> {
            type Error = ConversionError;

            fn try_from(x: &Decimal) -> Result<Self, ConversionError> {
                Self::from_decimal(x, None)
            }
        }
    };
}

operations!(UFixed256);

unsigned!(
    /// Unsigned 64-bit coefficient multiplied by `10^(-S)`.
    ///
    /// ```
    /// use numkit::{ConversionError, Rounding, UFixed64};
    /// type Cents = UFixed64<2>;
    /// let balance: Cents = "184467440737095516.15".parse()?;
    /// assert_eq!(balance.raw(), u64::MAX);
    /// let fee: Cents = "0.25".parse()?;
    /// assert_eq!(balance.checked_add(fee), Err(ConversionError::Range));
    /// let whole = balance.checked_rescale::<0>(Rounding::Down)?;
    /// assert_eq!(whole.raw(), 184467440737095516);
    /// # Ok::<(), ConversionError>(())
    /// ```
    UFixed64, u64
);

unsigned!(
    /// Unsigned 128-bit coefficient multiplied by `10^(-S)`.
    ///
    /// Split a balance in units of `10^-18` without rounding the intermediate product.
    ///
    /// ```
    /// use numkit::{ConversionError, Rounding, UFixed128};
    /// type Balance = UFixed128<18>;
    /// type Count = UFixed128<0>;
    /// let share: Balance = Balance::MAX.checked_mul_div_to(
    ///     Count::from_raw(2), Count::from_raw(3), Rounding::Down,
    /// )?;
    /// assert_eq!(share.raw(), (u128::MAX / 3) * 2);
    /// # Ok::<(), ConversionError>(())
    /// ```
    UFixed128, u128
);
