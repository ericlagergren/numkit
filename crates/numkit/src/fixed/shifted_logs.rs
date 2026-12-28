//! Single-rounded logarithms of x and 1+x on fixed and runtime scales.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256,
};
use crate::{
    ConversionError, Rounding, bounded::Value, elementary::approx::Log, interchange::fixed_log,
};

/// Compare full representations including stored scales.
const fn agree(a: Value, b: Value) -> bool {
    a.neg == b.neg && a.e == b.e && a.m.const_eq(&b.m)
}

/// Compact coefficients widen before entering the common workspace.
macro_rules! logarithms {
    ($($wide:ident)?) => {
        /// Round ln(x) directly at the destination. Exact integer
        /// logarithms prefer scale zero on runtime formats.
        ///
        /// # Errors
        ///
        /// Negative inputs give [`ConversionError::NonFinite`], and
        /// zero gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_ln(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::Natural, mode)
        }

        /// Round log₂(x) directly at the destination. Exact integer
        /// logarithms prefer scale zero on runtime formats.
        ///
        /// # Errors
        ///
        /// Negative inputs give [`ConversionError::NonFinite`], and
        /// zero gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_log2(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::Binary, mode)
        }

        /// Round log₁₀(x) directly at the destination. Exact integer
        /// logarithms prefer scale zero on runtime formats.
        ///
        /// # Errors
        ///
        /// Negative inputs give [`ConversionError::NonFinite`], and
        /// zero gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_log10(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::Decimal, mode)
        }

        /// Round ln(1+x) directly at the destination. Both zero
        /// signs retain their sign and scale.
        ///
        /// # Errors
        ///
        /// Inputs below −1 give [`ConversionError::NonFinite`], and
        /// −1 gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_ln_1p(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::PlusOne, mode)
        }

        /// Round log₂(1+x) directly at the destination. Both zero
        /// signs retain their sign and scale. Exact nonzero integer
        /// logarithms prefer scale zero on runtime formats.
        ///
        /// # Errors
        ///
        /// Inputs below −1 give [`ConversionError::NonFinite`], and
        /// −1 gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_log2p1(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::BinaryPlusOne, mode)
        }

        /// Round log₁₀(1+x) directly at the destination. Both zero
        /// signs retain their sign and scale. Exact nonzero integer
        /// logarithms prefer scale zero on runtime formats.
        ///
        /// # Errors
        ///
        /// Inputs below −1 give [`ConversionError::NonFinite`], and
        /// −1 gives [`ConversionError::DivisionByZero`]. Overflow gives
        /// [`ConversionError::Range`]. Unresolved rounding in the fixed
        /// workspace gives [`ConversionError::Inexact`].
        pub const fn checked_log10p1(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_log(Log::DecimalPlusOne, mode)
        }

        /// A single overflowing endpoint leaves the result unresolved.
        const fn round_log(
            self,
            op: Log,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            let x = self.fields()$(.$wide())?;
            let (a, b) = match fixed_log(x, op) {
                Ok(bounds) => bounds,
                Err(e) => return Err(e),
            };
            let lo = Self::fit(a, Some(mode));
            let Some(b) = b else {
                return lo;
            };
            match (lo, Self::fit(b, Some(mode))) {
                (Ok(l), Ok(h)) if agree(l.fields()$(.$wide())?, h.fields()$(.$wide())?) => Ok(l),
                (Err(ConversionError::Range), Err(ConversionError::Range)) => {
                    Err(ConversionError::Range)
                }
                _ => Err(ConversionError::Inexact),
            }
        }
    };
}

impl<const S: i16> Fixed32<S> {
    logarithms!(wide);
}
impl<const S: i16> Fixed64<S> {
    logarithms!(wide);
}
impl<const S: i16> Fixed96<S> {
    logarithms!(wide);
}
impl<const S: i16> Fixed128<S> {
    logarithms!(wide);
}
impl<const S: i16> Fixed256<S> {
    logarithms!();
}
impl<const P: i16, const S: i16> Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    logarithms!();
}
impl Scaled96 {
    logarithms!(wide);
}
impl Scaled128 {
    logarithms!(wide);
}
impl Scaled256 {
    logarithms!();
}
impl Compact64 {
    logarithms!(wide);
}
impl DotNetDecimal {
    logarithms!(wide);
}
