//! Single-round conversion between decimal values and 64-bit binary fixed point.

use core::cmp::Ordering;

use super::{FractionalBits, Q64, UQ64};
use crate::{
    ConversionError, Rounding, Status,
    bounded::{Value, Wide, scale_256},
    limbs,
};

/// Scale a finite magnitude by 2^f before cutting fractional decimal digits.
/// Bounded coefficients have at most 256 bits. Decimal callers allow up
/// to 86 digits for Q64 or 115 digits for Q128 before the binary shift.
pub(super) const fn raw_parts(
    x: Value,
    f: u8,
    limit: i64,
) -> Result<(u128, bool, Ordering), ConversionError> {
    if x.exact_zero() {
        return Ok((0, false, Ordering::Less));
    }
    if x.adjusted() > limit {
        return Err(ConversionError::Range);
    }
    let m = Wide::from_limbs(limbs::shift_left(x.m.into_limbs(), f as u32));
    let (q, lost, half) = if x.e >= 0 {
        // At most 39 original integral places and 39 more from 2^f.
        Value::new(x.neg, scale_256(m, x.e as u32), 0).cut_word(0)
    } else {
        Value::new(x.neg, m, x.e).cut_word(-x.e)
    };
    match q {
        Some(q) => Ok((q, lost, half)),
        None => Err(ConversionError::Range),
    }
}

/// Round a shifted magnitude for a signed or unsigned 64-bit word.
const fn raw(x: Value, f: u8, mode: Rounding) -> Result<(i128, Status), ConversionError> {
    let (q, lost, half) = match raw_parts(x, f, 19) {
        Ok(parts) => parts,
        Err(e) => return Err(e),
    };
    if q > u64::MAX as u128 {
        return Err(ConversionError::Range);
    }
    let up = lost && mode.increment(x.neg, (q & 1) as u8, half);
    let magnitude = q as i128 + up as i128;
    let status = if lost {
        Status(Status::INEXACT.0 | Status::ROUNDED.0)
    } else {
        Status::EMPTY
    };
    Ok((if x.neg { -magnitude } else { magnitude }, status))
}

/// Cancel common powers of two before selecting the decimal quantum.
/// Zero and integers use exponent zero.
const fn parts(n: i128, f: u8) -> (u64, u8) {
    let m = n.unsigned_abs() as u64;
    let zeros = m.trailing_zeros() as u8;
    let drop = if zeros < f { zeros } else { f };
    if m == 0 {
        (0, 0)
    } else {
        (m >> drop, f - drop)
    }
}

/// Convert a binary fraction to its exact finite decimal expansion. At
/// most 64 + ceil(64 log₂ 5) bits are needed before destination rounding.
const fn expansion(n: i128, f: u8) -> Value {
    let (m, k) = parts(n, f);
    let coeff = crate::binary::scale_fives(limbs::word(m), k as u32);
    Value::new(n < 0, Wide::from_limbs(coeff), -(k as i64))
}

/// Input conversions for one Q type, with a shared signed intermediate.
macro_rules! to_binary {
    ($name:ident,$round:ident,$exact:ident,$value:ident $(,$qual:ident)?)=>{
        /// Round directly to the binary fixed-point grid, with no
        /// intermediate floating-point rounding. An inexact result sets
        /// `ROUNDED` and `INEXACT`. Both decimal zero signs give raw zero.
        /// `ZeroFiveUp` rounds inexact values to an odd raw integer.
        ///
        /// # Errors
        ///
        /// Rejects a nonfinite input or a rounded value outside the
        /// destination word. A negative input may round to unsigned zero.
        pub $($qual)? fn $round<const F:u8>(&self,mode:Rounding)->Result<($name<F>,Status),ConversionError>
        where ():FractionalBits<F>{
            let x=match $value!(self){Ok(x)=>x,Err(e)=>return Err(e)};
            let (n,status)=match raw(x,F,mode){Ok(v)=>v,Err(e)=>return Err(e)};
            match $name::<F>::narrow(n){Ok(q)=>Ok((q,status)),Err(e)=>Err(e)}
        }

        /// Convert exactly to the binary fixed-point grid.
        ///
        /// # Errors
        ///
        /// Rejects nonfinite inputs, nearest-even overflow and values that
        /// would require rounding to a different numerical value.
        pub $($qual)? fn $exact<const F:u8>(&self)->Result<$name<F>,ConversionError>
        where ():FractionalBits<F>{
            match self.$round::<F>(Rounding::HalfEven){
                Ok((q,flags)) if flags.is_empty()=>Ok(q),
                Ok(_)=>Err(ConversionError::Inexact),
                Err(e)=>Err(e),
            }
        }
    };
}

/// Reject NaNs and infinities before accessing the decimal coefficient.
macro_rules! bounded_value {
    ($x:expr) => {
        match $x.finite_value() {
            Some(v) => Ok(v),
            None => Err(ConversionError::NonFinite),
        }
    };
}

/// Bounded decimal formats share the same finite decomposition and
/// destination rounding machinery as the decimal reductions.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $p:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? crate::$t$(<$($s),+>)? $(where ():crate::NumericPrecision<$p>)? {
            to_binary!(Q64,to_q64_round,to_q64_exact,bounded_value,const);
            to_binary!(UQ64,to_uq64_round,to_uq64_exact,bounded_value,const);

            /// Round a signed Q value once at the destination decimal precision.
            ///
            /// # Errors
            ///
            /// Rejects fixed-point overflow.
            pub const fn from_q64_round<const F:u8>(x:Q64<F>,mode:Rounding)->Result<(Self,Status),ConversionError>
            where ():FractionalBits<F>{
                Self::finish_reduction(expansion(x.raw() as i128,F),mode)
            }

            /// Round an unsigned Q value once at the destination decimal precision.
            ///
            /// # Errors
            ///
            /// Rejects fixed-point overflow.
            pub const fn from_uq64_round<const F:u8>(x:UQ64<F>,mode:Rounding)->Result<(Self,Status),ConversionError>
            where ():FractionalBits<F>{
                Self::finish_reduction(expansion(x.raw() as i128,F),mode)
            }
        }
    };
}
crate::traits::decompose::formats!(bounded);

/// Clip the input beyond every possible rounding boundary. Every grid
/// point and midpoint for F ≤ 64 is a multiple of 10⁻⁶⁵. Replacing a
/// discarded nonzero tail by 10⁻⁶⁶ preserves its side of every boundary.
#[cfg(feature = "alloc")]
fn prefix(x: &crate::Decimal) -> Result<Value, ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if x.is_zero() {
        return Ok(Value::new(false, Wide::ZERO, 0));
    }
    if x.adjusted() > 19 {
        return Err(ConversionError::Range);
    }
    let cut = (-65 - x.exp).max(0);
    let (words, sticky) = x.coeff.binary_prefix::<8>(cut);
    let mut words = words.ok_or(ConversionError::Range)?;
    let mut e = x.exp + cut;
    if sticky {
        words = limbs::scale(words, 10, 1).0;
        e -= 1;
    }
    Ok(Value::new(x.is_sign_negative(), Wide::from_limbs(words), e))
}

/// Read just enough of an arbitrary-precision decimal for the grid.
#[cfg(feature = "alloc")]
macro_rules! decimal_value {
    ($x:expr) => {
        prefix($x)
    };
}

#[cfg(feature = "alloc")]
impl crate::Decimal {
    to_binary!(Q64, to_q64_round, to_q64_exact, decimal_value);
    to_binary!(UQ64, to_uq64_round, to_uq64_exact, decimal_value);
}

/// Retain the exact terminating expansion of the binary input.
#[cfg(feature = "alloc")]
macro_rules! to_decimal {
    ($name:ident) => {
        impl<const F: u8> From<$name<F>> for crate::Decimal
        where
            (): FractionalBits<F>,
        {
            fn from(x: $name<F>) -> Self {
                let v = expansion(x.raw() as i128, F);
                Self::raw(v.neg, crate::coeff::leaf(&v.m.into_limbs()), v.e)
            }
        }
    };
}
#[cfg(feature = "alloc")]
to_decimal!(Q64);
#[cfg(feature = "alloc")]
to_decimal!(UQ64);
