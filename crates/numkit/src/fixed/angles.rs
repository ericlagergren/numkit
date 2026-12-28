//! Single-rounded half-turn trigonometry on fixed and runtime scales.

use super::{
    Compact64, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    NumericPrecision, Scaled96, Scaled128, Scaled256,
};
use crate::{ConversionError, Rounding, bounded::Value, elementary::Trig, interchange::fixed_turn};

/// Compare full representations including stored scales.
const fn agree(a: Value, b: Value) -> bool {
    a.neg == b.neg && a.e == b.e && a.m.const_eq(&b.m)
}

/// Compact coefficients widen before entering the common workspace.
macro_rules! turns {
    ($($wide:ident)?) => {
        /// Round sin(πx) once after exact decimal reduction.
        /// Integers give zero with the sign of the input.
        /// A zero input retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. Unresolved rounding
        /// in the fixed workspace gives [`ConversionError::Inexact`].
        pub const fn checked_sin_pi(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_turn(Trig::Sin, mode)
        }

        /// Round cos(πx) once after exact decimal reduction.
        /// Odd half-integers give positive zero.
        ///
        /// # Errors
        ///
        /// Overflow gives [`ConversionError::Range`]. Unresolved rounding
        /// in the fixed workspace gives [`ConversionError::Inexact`].
        pub const fn checked_cos_pi(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_turn(Trig::Cos, mode)
        }

        /// Round tan(πx) once after exact decimal reduction.
        /// Zero at odd integers reverses the input sign.
        /// A zero input retains its sign and scale.
        ///
        /// # Errors
        ///
        /// Odd half-integers give [`ConversionError::DivisionByZero`].
        /// Overflow gives [`ConversionError::Range`]. Unresolved rounding
        /// in the fixed workspace gives [`ConversionError::Inexact`].
        pub const fn checked_tan_pi(self, mode: Rounding) -> Result<Self, ConversionError> {
            self.round_turn(Trig::Tan, mode)
        }

        /// A single overflowing endpoint leaves the result unresolved.
        const fn round_turn(
            self,
            op: Trig,
            mode: Rounding,
        ) -> Result<Self, ConversionError> {
            let x = self.fields()$(.$wide())?;
            let (a, b) = match fixed_turn(x, op) {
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
    turns!(wide);
}
impl<const S: i16> Fixed64<S> {
    turns!(wide);
}
impl<const S: i16> Fixed96<S> {
    turns!(wide);
}
impl<const S: i16> Fixed128<S> {
    turns!(wide);
}
impl<const S: i16> Fixed256<S> {
    turns!();
}
impl<const P: i16, const S: i16> Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    turns!();
}
impl Scaled96 {
    turns!(wide);
}
impl Scaled128 {
    turns!(wide);
}
impl Scaled256 {
    turns!();
}
impl Compact64 {
    turns!(wide);
}
impl DotNetDecimal {
    turns!(wide);
}
