#![no_std]
#![doc = include_str!("../README.md")]

use defmt::{Format, Formatter};
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DecimalClassify, DecimalEncoding,
    DecimalInspect, Digits, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64,
    Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, Scaled96, Scaled128, Scaled256, Status,
    UFixed64, UFixed128,
};

/// A bounded decimal displayed as its signed coefficient and decimal exponent.
/// Finite values preserve their quantum and zero sign. Infinities and NaNs
/// retain sign and class. Use [`Raw`] for NaN payloads and redundant encodings.
#[derive(Clone, Copy, Debug)]
pub struct Value<T>(pub T);

/// Up to nine decimal digits fit in a u32.
fn group(digits: &mut Digits, count: usize) -> u32 {
    digits.take(count).fold(0, |n, d| n * 10 + u32::from(d))
}

fn decimal<T: DecimalClassify + DecimalInspect<DigitIter = Digits>>(x: &T, f: Formatter<'_>) {
    if x.is_sign_negative() {
        defmt::write!(f, "-");
    }
    if x.is_infinite() {
        defmt::write!(f, "Infinity");
    } else if x.is_signaling() {
        defmt::write!(f, "sNaN");
    } else if x.is_nan() {
        defmt::write!(f, "NaN");
    } else {
        // Send binary groups. The host supplies leading zeros within each
        // subsequent group. No work depends on the exponent magnitude.
        let mut digits = x.digits();
        let first = (digits.len() - 1) % 9 + 1;
        defmt::write!(f, "{=u32}", group(&mut digits, first));
        while digits.len() != 0 {
            defmt::write!(f, "{=u32:09}", group(&mut digits, 9));
        }
        defmt::write!(f, "e{=i64}", x.exponent());
    }
}

macro_rules! bounded {
    ($($t:ident $(<$($s:ident),+>)? $(where $p:ident)?),+ $(,)?) => {$(
        impl$(<$(const $s: i16),+>)? Format for Value<$t$(<$($s),+>)?>
        $(where (): NumericPrecision<$p>)? {
            fn format(&self, f: Formatter<'_>) {
                decimal(&self.0, f);
            }
        }
    )+};
}

bounded!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Fixed32<S>, Fixed64<S>, Fixed96<S>, Fixed128<S>, Fixed256<S>, Numeric<P, S> where P,
    Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal,
);

impl<const S: i16> Format for Value<UFixed64<S>> {
    fn format(&self, f: Formatter<'_>) {
        defmt::write!(f, "{=u64}e{=i32}", self.0.raw(), -i32::from(S));
    }
}

impl<const S: i16> Format for Value<UFixed128<S>> {
    fn format(&self, f: Formatter<'_>) {
        defmt::write!(f, "{=u128}e{=i32}", self.0.raw(), -i32::from(S));
    }
}

/// Original BID or DPD bytes, most significant first, printed in hex.
/// Include the format name in the log message to identify the encoding.
#[derive(Clone, Copy, Debug)]
pub struct Raw<T>(pub T);

impl<T: DecimalEncoding> Format for Raw<T> {
    fn format(&self, f: Formatter<'_>) {
        let bytes = self.0.to_be_bytes();
        defmt::write!(f, "{=[u8]:02x}", bytes.as_ref());
    }
}

// Map public conditions by name. No transmute or assumption about the
// private representation of Status is necessary.
macro_rules! flags {
    ($($condition:ident = $bit:literal),+ $(,)?) => {
        defmt::bitflags! {
            /// Named arithmetic flags. Construct with `Flags::from(status)`.
            pub struct Flags: u16 {
                $(
                    #[doc = stringify!($condition)]
                    const $condition = 1 << $bit;
                )+
            }
        }

        impl From<Status> for Flags {
            fn from(status: Status) -> Self {
                let mut result = Self::empty();
                $(
                    if status.contains(Status::$condition) {
                        result.insert(Self::$condition);
                    }
                )+
                result
            }
        }
    };
}

flags!(
    CLAMPED = 0,
    CONVERSION_SYNTAX = 1,
    DIVISION_BY_ZERO = 2,
    DIVISION_IMPOSSIBLE = 3,
    DIVISION_UNDEFINED = 4,
    INEXACT = 5,
    INVALID_OPERATION = 6,
    OVERFLOW = 7,
    ROUNDED = 8,
    SUBNORMAL = 9,
    UNDERFLOW = 10,
    INSUFFICIENT_STORAGE = 11,
    INVALID_CONTEXT = 12,
    LOST_DIGITS = 13,
);
