//! Primitive conversions and formatting for bounded numbers.

use core::fmt;

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Conversion, ConversionError, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Kind,
    Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status, UFixed64, UFixed128, UFixed256,
    binary, fixed::rescaled, interchange::Decoded, limbs, literal,
};

impl crate::bounded::Value {
    /// Narrow a wide signed magnitude only after removing the scale.
    const fn integer_magnitude(self) -> Result<u128, ConversionError> {
        self.scaled(0, None)
    }
}

impl Decoded {
    /// Reject fractions before narrowing to a primitive integer. A
    /// magnitude of 2^127 is allowed when the signed result is negative.
    const fn integer_magnitude(self) -> Result<u128, ConversionError> {
        if !matches!(self.kind, Kind::Finite) {
            return Err(ConversionError::NonFinite);
        }
        match rescaled(self.neg, limbs::unpair(self.coeff), -self.exp, None) {
            Ok(m) => Ok(limbs::pair::<2>(m)),
            Err(e) => Err(e),
        }
    }
}

/// Signed and unsigned inputs use different magnitude extraction so
/// both u128::MAX and i128::MIN can be transported exactly.
macro_rules! integer {
    ($ty:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $int:ty, $sign:ident) => {
        impl$(<$(const $s: i16),+>)? TryFrom<$int> for $ty$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            type Error = ConversionError;

            fn try_from(n: $int) -> Result<Self, Self::Error> {
                Self::from_integer(integer!(@input $sign, n))
            }
        }

        integer!(@out $ty$(<$($s),+>)? $(where $prec)?, $int, $sign);
    };
    (@out $ty:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $int:ty, $sign:ident) => {
        impl$(<$(const $s: i16),+>)? TryFrom<$ty$(<$($s),+>)?> for $int $(where (): crate::NumericPrecision<$prec>)? {
            type Error = ConversionError;

            fn try_from(x: $ty$(<$($s),+>)?) -> Result<Self, Self::Error> {
                let v = x.fields();
                let m = v.integer_magnitude()?;
                integer!(@output $sign, v, m)
            }
        }

        impl$(<$(const $s: i16),+>)? TryFrom<&$ty$(<$($s),+>)?> for $int $(where (): crate::NumericPrecision<$prec>)? {
            type Error = ConversionError;

            fn try_from(x: &$ty$(<$($s),+>)?) -> Result<Self, Self::Error> {
                Self::try_from(*x)
            }
        }
    };
    (@input signed, $n:ident) => { Decoded::finite($n < 0, $n.unsigned_abs() as u128, 0) };
    (@input unsigned, $n:ident) => { Decoded::finite(false, $n as u128, 0) };
    (@output signed, $v:ident, $m:ident) => {
        Self::try_from(crate::fixed::signed($m, $v.neg)?).map_err(|_| ConversionError::Range)
    };
    (@output unsigned, $v:ident, $m:ident) => {{
        if $v.neg && $m != 0 {
            return Err(ConversionError::Range);
        }
        Self::try_from($m).map_err(|_| ConversionError::Range)
    }};
}

/// The 96-bit coefficient holds every machine word at scale zero.
macro_rules! lossless {
    ($($int:ty, $sign:ident);+) => {
        $(
            impl From<$int> for DotNetDecimal {
                fn from(n: $int) -> Self {
                    let x = integer!(@input $sign, n);
                    Self::integer(x.neg, x.coeff as u64)
                }
            }

            integer!(@out DotNetDecimal, $int, $sign);
        )+
    };
}

/// Instantiate the conversions at all Rust integer widths.
macro_rules! primitives {
    ($ty:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $family:ident) => {
        impl$(<$(const $s: i16),+>)? $ty$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            primitives!(@from_float $family);

            /// Import the shortest decimal significand that round-trips
            /// through binary32, without first widening to binary64.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite inputs, overflow and loss of decimal
            /// precision or a negative zero sign.
            pub fn from_f32_shortest(x: f32) -> Result<Self, ConversionError> {
                Self::from_shortest(binary::shortest(x)?)
            }

            /// Import the shortest decimal significand that round-trips
            /// through binary64. For example, 0.1 becomes one tenth.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite inputs, overflow and loss of decimal
            /// precision or a negative zero sign.
            pub fn from_f64_shortest(x: f64) -> Result<Self, ConversionError> {
                Self::from_shortest(binary::shortest(x)?)
            }

            /// The shortest decimal must fit exactly in the destination.
            fn from_shortest((neg, coeff, exp): (bool, u128, i64)) -> Result<Self, ConversionError> {
                let input = crate::bounded::Value::new(neg, crate::bounded::Wide::from(coeff), exp);
                let (out, status) = primitives!(@fit_shortest $family, input);
                if status.contains(Status::OVERFLOW) {
                    Err(ConversionError::Range)
                } else if status.contains(Status::INEXACT) || out.is_sign_negative() != neg {
                    Err(ConversionError::Inexact)
                } else {
                    Ok(out)
                }
            }

            /// Round once to the requested 16-bit layout with ties to even.
            /// Signed zeros and infinities are exact. NaNs retain only their sign.
            pub const fn to_half_bits(&self, format: crate::HalfFormat) -> Conversion<u16> {
                binary::signed16(self.is_sign_negative(), self.binary(format.layout()))
            }

            /// Round directly to binary16 or bfloat16 and compare the signed
            /// result with this decimal. NaNs have no ordering. See
            /// [`Self::to_f32_round`] for the rounding conventions.
            pub const fn to_half_bits_round(&self, format: crate::HalfFormat, mode: Rounding) -> (u16, Option<core::cmp::Ordering>) {
                let (bits, order) = self.binary_round(format.layout(), mode);
                (binary::signed16(self.is_sign_negative(), bits).value(), order)
            }

            /// Round to the nearest binary32 value, breaking ties to even.
            /// Signed zeros and infinities are exact. NaNs, overflow and
            /// nonzero values rounded to zero are inexact.
            pub const fn to_f32(&self) -> Conversion<f32> {
                binary::signed32(self.is_sign_negative(), self.binary(binary::F32))
            }

            /// Round to the nearest binary64 value, breaking ties to even.
            /// Signed zeros and infinities are exact. NaNs, overflow and
            /// nonzero values rounded to zero are inexact.
            pub const fn to_f64(&self) -> Conversion<f64> {
                binary::signed64(self.is_sign_negative(), self.binary(binary::F64))
            }

            /// Round the magnitude once at the requested binary precision.
            const fn binary(&self, format: binary::Format) -> Conversion<u64> {
                match self.finite_value() {
                    Some(v) => format.bounded(v.m, v.e),
                    None => format.special(self.is_nan()),
                }
            }

            /// Round directly to binary32 and compare the result with this decimal.
            /// A NaN has no ordering. Signed zeros and infinities compare equal.
            /// `ZeroFiveUp` rounds inexact values to an odd binary significand.
            pub const fn to_f32_round(&self, mode: crate::Rounding) -> (f32, Option<core::cmp::Ordering>) {
                let (bits, order) = self.binary_round(crate::binary::F32, mode);
                (crate::binary::signed32(self.is_sign_negative(), bits).value(), order)
            }

            /// Round directly to binary64 and compare the result with this decimal.
            /// A NaN has no ordering. Signed zeros and infinities compare equal.
            /// `ZeroFiveUp` rounds inexact values to an odd binary significand.
            pub const fn to_f64_round(&self, mode: crate::Rounding) -> (f64, Option<core::cmp::Ordering>) {
                let (bits, order) = self.binary_round(crate::binary::F64, mode);
                (crate::binary::signed64(self.is_sign_negative(), bits).value(), order)
            }

            /// Only a finite input needs a rounding decision.
            const fn binary_round(&self, format: crate::binary::Format, mode: crate::Rounding) -> (crate::Conversion<u64>, Option<core::cmp::Ordering>) {
                if let Some(v) = self.finite_value() {
                    let (bits, order) = format.bounded_cut(v.m, v.e).round(self.is_sign_negative(), mode);
                    (bits, Some(order))
                } else {
                    let nan = self.is_nan();
                    (format.special(nan), if nan { None } else { Some(core::cmp::Ordering::Equal) })
                }
            }

            /// Convert a signed magnitude at exponent zero without rounding.
            const fn from_integer(n: Decoded) -> Result<Self, ConversionError> {
                primitives!(@convert $family, n)
            }
        }

        primitives!(@integers $ty$(<$($s),+>)? $(where $prec)?);

        impl$(<$(const $s: i16),+>)? fmt::LowerExp for $ty$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                primitives!(@scientific $ty, self.fields(), f, 'e')
            }
        }

        impl$(<$(const $s: i16),+>)? fmt::UpperExp for $ty$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                primitives!(@scientific $ty, self.fields(), f, 'E')
            }
        }
    };
    (@fit_shortest ieee, $input:ident) => { Self::reduction_round($input, Rounding::HalfEven) };
    (@fit_shortest fixed, $input:ident) => { Self::finish_reduction($input, Rounding::HalfEven)? };
    (@from_float ieee) => {
        /// Convert an exact 16-bit binary input with ties to even.
        /// NaNs retain only their sign and are inexact.
        pub const fn from_half_bits(bits: u16, format: crate::HalfFormat) -> Conversion<Self> {
            Self::from_f32(format.to_f32(bits))
        }

        /// Round an exact 16-bit binary input once with the selected mode.
        /// NaNs retain only their sign and are inexact.
        pub const fn from_half_bits_round(bits: u16, format: crate::HalfFormat, mode: Rounding) -> Conversion<Self> {
            Self::from_f32_round(format.to_f32(bits), mode)
        }

        /// Round the exact binary32 value to nearest, breaking ties to even.
        /// Infinities and signed zeros are exact. NaNs retain only their sign.
        pub const fn from_f32(x: f32) -> Conversion<Self> {
            Self::from_f32_round(x, Rounding::HalfEven)
        }

        /// Round the exact binary64 value to nearest, breaking ties to even.
        /// Infinities and signed zeros are exact. NaNs and overflow are inexact.
        pub const fn from_f64(x: f64) -> Conversion<Self> {
            Self::from_f64_round(x, Rounding::HalfEven)
        }

        /// Round the exact binary32 input once with the selected decimal mode.
        pub const fn from_f32_round(x: f32, mode: Rounding) -> Conversion<Self> {
            Self::from_f64_round(binary::widen(x), mode)
        }

        /// Round the exact binary64 input once with the selected decimal mode.
        /// Signed zeros and infinities are exact. NaNs retain only their
        /// sign and are inexact. Overflow is inexact, including when the
        /// selected mode returns the largest finite magnitude.
        pub const fn from_f64_round(x: f64, mode: Rounding) -> Conversion<Self> {
            if x.is_nan() {
                return Conversion::Inexact(Self::NAN.with_sign(x.is_sign_negative()));
            }
            if x.is_infinite() {
                return Conversion::Exact(Self::INFINITY.with_sign(x.is_sign_negative()));
            }
            let (value, status) = Self::reduction_round(binary::finite(x), mode);
            if status.contains(Status::INEXACT) {
                Conversion::Inexact(value)
            } else {
                Conversion::Exact(value)
            }
        }
    };
    (@from_float fixed) => {
        /// Convert an exact 16-bit binary input with ties to even.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_half_bits(bits: u16, format: crate::HalfFormat) -> Result<Conversion<Self>, ConversionError> {
            Self::from_f32(format.to_f32(bits))
        }

        /// Round an exact 16-bit binary input once with the selected mode.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_half_bits_round(bits: u16, format: crate::HalfFormat, mode: Rounding) -> Result<Conversion<Self>, ConversionError> {
            Self::from_f32_round(format.to_f32(bits), mode)
        }

        /// Round the exact binary32 value to nearest, breaking ties to even.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_f32(x: f32) -> Result<Conversion<Self>, ConversionError> {
            Self::from_f32_round(x, Rounding::HalfEven)
        }

        /// Round the exact binary64 value to nearest, breaking ties to even.
        /// Losing the sign of negative zero counts as inexact.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_f64(x: f64) -> Result<Conversion<Self>, ConversionError> {
            Self::from_f64_round(x, Rounding::HalfEven)
        }

        /// Round the exact binary32 input once with the selected decimal mode.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_f32_round(x: f32, mode: Rounding) -> Result<Conversion<Self>, ConversionError> {
            Self::from_f64_round(x as f64, mode)
        }

        /// Round the exact binary64 input once with the selected decimal mode.
        /// Losing the sign of negative zero counts as inexact.
        ///
        /// # Errors
        /// Rejects nonfinite inputs and values outside the destination range.
        pub const fn from_f64_round(x: f64, mode: Rounding) -> Result<Conversion<Self>, ConversionError> {
            if !x.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            match Self::finish_reduction(binary::finite(x), mode) {
                Ok((value, status)) => {
                    if status.contains(Status::INEXACT) || value.is_sign_negative() != x.is_sign_negative() {
                        Ok(Conversion::Inexact(value))
                    } else {
                        Ok(Conversion::Exact(value))
                    }
                }
                Err(e) => Err(e),
            }
        }
    };
    (@integers DotNetDecimal) => {
        lossless!(
            i8, signed; i16, signed; i32, signed; i64, signed; isize, signed;
            u8, unsigned; u16, unsigned; u32, unsigned; u64, unsigned; usize, unsigned
        );
        integer!(DotNetDecimal, i128, signed);
        integer!(DotNetDecimal, u128, unsigned);
    };
    (@integers $ty:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        integer!($ty$(<$($s),+>)? $(where $prec)?, i8, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, i16, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, i32, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, i64, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, i128, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, isize, signed);
        integer!($ty$(<$($s),+>)? $(where $prec)?, u8, unsigned);
        integer!($ty$(<$($s),+>)? $(where $prec)?, u16, unsigned);
        integer!($ty$(<$($s),+>)? $(where $prec)?, u32, unsigned);
        integer!($ty$(<$($s),+>)? $(where $prec)?, u64, unsigned);
        integer!($ty$(<$($s),+>)? $(where $prec)?, u128, unsigned);
        integer!($ty$(<$($s),+>)? $(where $prec)?, usize, unsigned);
    };
    (@scientific Bid256, $v:expr, $f:ident, $e:literal) => { $v.display($f,Some($e)) };
    (@scientific Dpd256, $v:expr, $f:ident, $e:literal) => { $v.display($f,Some($e)) };
    (@scientific Scaled256, $v:expr, $f:ident, $e:literal) => {
        literal::scientific_finite($v, $f, $e)
    };
    (@scientific Numeric, $v:expr, $f:ident, $e:literal) => {
        literal::scientific_finite($v, $f, $e)
    };
    (@scientific Fixed256, $v:expr, $f:ident, $e:literal) => {
        literal::scientific_finite($v, $f, $e)
    };
    (@scientific $ty:ident, $v:expr, $f:ident, $e:literal) => {
        literal::scientific($v, $f, $e)
    };
    (@convert ieee, $n:ident) => { Self::exact($n) };
    (@convert fixed, $n:ident) => { Self::fit($n.wide(), None) };
}

primitives!(Bid32, ieee);
primitives!(Bid64, ieee);
primitives!(Bid96, ieee);
primitives!(Bid128, ieee);
primitives!(Bid256, ieee);
primitives!(Dpd32, ieee);
primitives!(Dpd64, ieee);
primitives!(Dpd96, ieee);
primitives!(Dpd128, ieee);
primitives!(Dpd256, ieee);
primitives!(Fixed32<S>, fixed);
primitives!(Scaled96, fixed);
primitives!(Scaled128, fixed);
primitives!(Compact64, fixed);
primitives!(Scaled256, fixed);
primitives!(Fixed64<S>, fixed);
primitives!(Fixed96<S>, fixed);
primitives!(Fixed128<S>, fixed);
primitives!(Fixed256<S>, fixed);
primitives!(Numeric<P,S> where P, fixed);
primitives!(DotNetDecimal, fixed);
// Unsigned types accept mathematical integer inputs through their sign checks.
use crate::UScaled128;

primitives!(@integers UScaled128);
primitives!(@integers UFixed64<S>);
primitives!(@integers UFixed128<S>);
primitives!(@integers UFixed256<S>);
