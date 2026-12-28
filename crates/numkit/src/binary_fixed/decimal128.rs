//! Direct decimal conversions for 128-bit binary fixed point.

use core::cmp::Ordering;

use super::{FractionalBits128, Q128, UQ128, decimal::raw_parts};
use crate::{
    ConversionError, Rounding, Status,
    binary::scale_fives,
    bounded::{Value, Wide},
    limbs,
};

/// Sign, truncated word, inexactness and remainder compared to half.
type Parts = (bool, u128, bool, Ordering);

/// A bounded coefficient occupies at most 256 bits, leaving room for
/// the 128-bit binary shift before the decimal cut.
const fn direct(x: Value, f: u8) -> Result<Parts, ConversionError> {
    match raw_parts(x, f, 38) {
        Ok((q, lost, half)) => Ok((x.neg, q, lost, half)),
        Err(e) => Err(e),
    }
}

/// Keep at most F + 1 fractional decimal places. For
/// P = floor(|x| × 10^(F+1)) and 0 ≤ t < 1, the desired raw magnitude is
/// (P + t) / (2 × 5^(F+1)). The denominator is even, so the discarded
/// tail affects only exactness and the direction of a midpoint tie.
#[cfg(feature = "alloc")]
fn decimal(x: &crate::Decimal, f: u8) -> Result<Parts, ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if x.is_zero() {
        return Ok((false, 0, false, Ordering::Less));
    }
    let neg = x.is_sign_negative();
    // If adjusted >= 128 - F, then |x| × 2^F >= 2^128. Otherwise P
    // has at most adjusted + F + 2 <= 129 digits whenever nonzero.
    if x.adjusted() >= 128 - i64::from(f) {
        return Err(ConversionError::Range);
    }
    // A short coefficient fits directly, even after shifting 128 bits.
    if x.precision() <= 115 {
        let m = x.coeff.binary_limbs().ok_or(ConversionError::Range)?;
        return direct(Value::new(neg, Wide::from_limbs(m), x.exp), f);
    }

    let shift = x.exp + i64::from(f) + 1;
    let (words, sticky) = x.coeff.binary_prefix::<8>((-shift).max(0));
    let mut prefix = words.ok_or(ConversionError::Range)?;
    if shift > 0 {
        let k = shift as u32;
        prefix = limbs::shift_left(scale_fives(prefix, k), k);
    }
    let d = scale_fives(limbs::word(2), u32::from(f) + 1);
    let (q, lost, half) = super::wide::quotient(prefix, [0; 8], d).ok_or(ConversionError::Range)?;
    let (lost, half) = crate::midpoint::with_tail(lost, half, sticky);
    Ok((neg, q, lost, half))
}

/// After canceling powers of two, m × 5^k has at most 426 bits.
const fn expansion((neg, m): (bool, u128), f: u8) -> Value {
    if m == 0 {
        return Value::new(false, Wide::ZERO, 0);
    }
    let zeros = m.trailing_zeros() as u8;
    let drop = if zeros < f { zeros } else { f };
    let k = f - drop;
    let coeff = scale_fives(limbs::unpair(m >> drop), k as u32);
    Value::new(neg, Wide::from_limbs(coeff), -(k as i64))
}

/// Check finiteness before scaling a bounded coefficient.
macro_rules! bounded_parts {
    ($x:expr,$f:expr) => {
        match $x.finite_value() {
            Some(v) => direct(v, $f),
            None => Err(ConversionError::NonFinite),
        }
    };
}

#[cfg(feature = "alloc")]
/// Use the clipped prefix for arbitrary-precision inputs.
macro_rules! decimal_parts {
    ($x:expr,$f:expr) => {
        decimal($x, $f)
    };
}

/// Both signedness choices use a common magnitude and final rounding.
macro_rules! convert {
    ($ty:ident, $round:ident, $exact:ident, $parts:ident $(, $qual:ident)?) => {
        /// Round directly to the 128-bit binary fixed-point grid.
        /// Inexact values report both `ROUNDED` and `INEXACT`.
        /// `ZeroFiveUp` rounds an inexact result to an odd raw word.
        ///
        /// # Errors
        ///
        /// Reject nonfinite inputs and rounded words outside the destination.
        /// A negative input may round to unsigned zero.
        pub $($qual)? fn $round<const F:u8>(&self, mode:Rounding) -> Result<($ty<F>, Status), ConversionError>
        where ():FractionalBits128<F> {
            let (neg,q,lost,half) = match $parts!(self,F) {
                Ok(v) => v,
                Err(e) => return Err(e),
            };
            $ty::<F>::convert(neg,q,lost,half,mode)
        }

        /// Require an exact 128-bit binary fixed-point representation.
        ///
        /// # Errors
        ///
        /// Reject nonfinite inputs, nearest-even overflow and inexact values.
        pub $($qual)? fn $exact<const F:u8>(&self) -> Result<$ty<F>, ConversionError>
        where ():FractionalBits128<F> {
            match self.$round::<F>(Rounding::HalfEven) {
                Ok((v,flags)) if flags.is_empty() => Ok(v),
                Ok(_) => Err(ConversionError::Inexact),
                Err(e) => Err(e),
            }
        }
    };
}

/// Keep the full finite expansion until destination rounding.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $p:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? crate::$t$(<$($s),+>)? $(where ():crate::NumericPrecision<$p>)? {
            convert!(Q128, to_q128_round, to_q128_exact, bounded_parts, const);
            convert!(UQ128, to_uq128_round, to_uq128_exact, bounded_parts, const);

            /// Round a signed 128-bit Q value once in this decimal format.
            ///
            /// # Errors
            ///
            /// Reject fixed-point overflow.
            pub const fn from_q128_round<const F:u8>(x:Q128<F>, mode:Rounding) -> Result<(Self, Status), ConversionError>
            where ():FractionalBits128<F> {
                Self::finish_reduction(expansion(x.magnitude(), F), mode)
            }

            /// Round an unsigned 128-bit Q value once in this decimal format.
            ///
            /// # Errors
            ///
            /// Reject fixed-point overflow.
            pub const fn from_uq128_round<const F:u8>(x:UQ128<F>, mode:Rounding) -> Result<(Self, Status), ConversionError>
            where ():FractionalBits128<F> {
                Self::finish_reduction(expansion(x.magnitude(), F), mode)
            }
        }
    };
}
crate::traits::decompose::formats!(bounded);

#[cfg(feature = "alloc")]
impl crate::Decimal {
    convert!(Q128, to_q128_round, to_q128_exact, decimal_parts);
    convert!(UQ128, to_uq128_round, to_uq128_exact, decimal_parts);
}

/// Reconstruct the entire terminating decimal expansion.
#[cfg(feature = "alloc")]
macro_rules! to_decimal {
    ($ty:ident) => {
        impl<const F: u8> From<$ty<F>> for crate::Decimal
        where
            (): FractionalBits128<F>,
        {
            fn from(x: $ty<F>) -> Self {
                let v = expansion(x.magnitude(), F);
                Self::raw(v.neg, crate::coeff::leaf(&v.m.into_limbs()), v.e)
            }
        }
    };
}
#[cfg(feature = "alloc")]
to_decimal!(Q128);
#[cfg(feature = "alloc")]
to_decimal!(UQ128);
