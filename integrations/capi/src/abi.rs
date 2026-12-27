//! Types and constants that cross the boundary. Every number here is part
//! of the ABI and is written out, so a reordering in numkit cannot move it.

use core::{cmp::Ordering, mem::MaybeUninit};

use numkit::{Bid32, Bid64, Bid128, ConversionError, Rounding, Scaled128, Status};

/// An IEEE 754 decimal32 value in the binary integer (BID) encoding.
///
/// Size 4, alignment of `uint32_t`. Every bit pattern is valid.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Word32 {
    /// The interchange word in native byte order.
    pub bits: u32,
}

/// An IEEE 754 decimal64 value in the binary integer (BID) encoding.
///
/// Size 8, alignment of `uint64_t`. Every bit pattern is valid.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Word64 {
    /// The interchange word in native byte order.
    pub bits: u64,
}

/// An IEEE 754 decimal128 value in the binary integer (BID) encoding.
///
/// Size 16, alignment of `uint64_t`. Every bit pattern is valid. The low
/// half comes first on every platform, and each half has native byte order.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Word128 {
    /// Bits 0 through 63 of the interchange word.
    pub lo: u64,
    /// Bits 64 through 127, with the sign on top.
    pub hi: u64,
}

/// A decimal with a signed 128-bit coefficient and a scale chosen at run
/// time. The value is `coefficient * 10^(-scale)`.
///
/// Size 24, alignment of `uint64_t`. The coefficient is in two's
/// complement. Every coefficient and scale is valid. Different members can
/// hold equal values, such as 1.5 and 1.50.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Scaled {
    /// Bits 0 through 63 of the coefficient.
    pub lo: u64,
    /// Bits 64 through 127 of the coefficient, with the sign on top.
    pub hi: u64,
    /// Number of decimal places. May be negative.
    pub scale: i32,
    /// Keeps the size at 24 bytes on every platform. Functions ignore it,
    /// even if it is uninitialized, and return zero.
    pub reserved: MaybeUninit<u32>,
}

// The offsets follow from repr(C) once these hold.
const _: () = {
    assert!(size_of::<Word32>() == 4 && align_of::<Word32>() == align_of::<u32>());
    assert!(size_of::<Word64>() == 8 && align_of::<Word64>() == align_of::<u64>());
    assert!(size_of::<Word128>() == 16 && align_of::<Word128>() == align_of::<u64>());
    assert!(size_of::<Scaled>() == 24 && align_of::<Scaled>() == align_of::<u64>());
};

/// Join two words.
const fn join(lo: u64, hi: u64) -> u128 {
    (hi as u128) << 64 | lo as u128
}

impl From<Word32> for Bid32 {
    fn from(x: Word32) -> Self {
        Self::from_bits(x.bits)
    }
}

impl From<Bid32> for Word32 {
    fn from(x: Bid32) -> Self {
        Self { bits: x.to_bits() }
    }
}

impl From<Word64> for Bid64 {
    fn from(x: Word64) -> Self {
        Self::from_bits(x.bits)
    }
}

impl From<Bid64> for Word64 {
    fn from(x: Bid64) -> Self {
        Self { bits: x.to_bits() }
    }
}

impl From<Word128> for Bid128 {
    fn from(x: Word128) -> Self {
        Self::from_bits(join(x.lo, x.hi))
    }
}

impl From<Bid128> for Word128 {
    fn from(x: Bid128) -> Self {
        let bits = x.to_bits();
        Self {
            lo: bits as u64,
            hi: (bits >> 64) as u64,
        }
    }
}

impl From<Scaled> for Scaled128 {
    fn from(x: Scaled) -> Self {
        Self::new(join(x.lo, x.hi) as i128, x.scale)
    }
}

impl From<Scaled128> for Scaled {
    fn from(x: Scaled128) -> Self {
        let bits = x.coefficient() as u128;
        Self {
            lo: bits as u64,
            hi: (bits >> 64) as u64,
            scale: x.scale(),
            reserved: MaybeUninit::new(0),
        }
    }
}

/// Rounding modes. Functions take a mode as `int32_t` and check it.
#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Mode {
    /// To nearest, ties to an even digit. IEEE 754 `roundTiesToEven`.
    HalfEven = 0,
    /// To nearest, ties away from zero. IEEE 754 `roundTiesToAway`.
    HalfUp = 1,
    /// To nearest, ties toward zero.
    HalfDown = 2,
    /// To nearest, ties toward positive infinity.
    HalfCeiling = 3,
    /// To nearest, ties toward negative infinity.
    HalfFloor = 4,
    /// Toward zero. IEEE 754 `roundTowardZero`.
    Down = 5,
    /// Away from zero.
    Up = 6,
    /// Toward positive infinity. IEEE 754 `roundTowardPositive`.
    Ceiling = 7,
    /// Toward negative infinity. IEEE 754 `roundTowardNegative`.
    Floor = 8,
    /// Away from zero if truncation leaves 0 or 5 as the last digit,
    /// otherwise toward zero.
    ZeroFiveUp = 9,
}

/// Check a rounding mode from C. None if the number is not a mode.
pub const fn rounding(mode: i32) -> Option<Rounding> {
    Some(match mode {
        0 => Rounding::HalfEven,
        1 => Rounding::HalfUp,
        2 => Rounding::HalfDown,
        3 => Rounding::HalfCeiling,
        4 => Rounding::HalfFloor,
        5 => Rounding::Down,
        6 => Rounding::Up,
        7 => Rounding::Ceiling,
        8 => Rounding::Floor,
        9 => Rounding::ZeroFiveUp,
        _ => return None,
    })
}

/// Result of a fixed-point function.
#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Error {
    /// Success.
    None = 0,
    /// The result does not fit the coefficient or the scale.
    Range = 1,
    /// An exact result was required and cannot be represented.
    Inexact = 2,
    /// The text is an infinity or a NaN.
    NonFinite = 3,
    /// The text is malformed.
    Invalid = 4,
    /// The divisor is zero.
    DivisionByZero = 5,
    /// The rounding mode is not one of the `numkit_rounding` values.
    InvalidRounding = 6,
    /// A pointer that must not be null is null.
    NullPointer = 7,
    /// A defect in numkit was contained. Please report it.
    Internal = 8,
}

impl From<ConversionError> for Error {
    fn from(e: ConversionError) -> Self {
        match e {
            ConversionError::Range => Self::Range,
            ConversionError::Inexact => Self::Inexact,
            ConversionError::NonFinite => Self::NonFinite,
            ConversionError::Invalid => Self::Invalid,
            ConversionError::DivisionByZero => Self::DivisionByZero,
        }
    }
}

/// Class of a floating-point value, in the order of IEEE 754 `class`.
#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Class {
    /// Signaling NaN of either sign.
    SignalingNan = 0,
    /// Quiet NaN of either sign.
    QuietNan = 1,
    /// Negative infinity.
    NegativeInfinity = 2,
    /// Negative normal number.
    NegativeNormal = 3,
    /// Negative subnormal number.
    NegativeSubnormal = 4,
    /// Negative zero.
    NegativeZero = 5,
    /// Positive zero.
    PositiveZero = 6,
    /// Positive subnormal number.
    PositiveSubnormal = 7,
    /// Positive normal number.
    PositiveNormal = 8,
    /// Positive infinity.
    PositiveInfinity = 9,
}

/// Result of a comparison.
#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Order {
    /// The first operand is less.
    Less = -1,
    /// The operands are equal.
    Equal = 0,
    /// The first operand is greater.
    Greater = 1,
    /// At least one operand is a NaN.
    Unordered = 2,
}

impl From<Ordering> for Order {
    fn from(order: Ordering) -> Self {
        match order {
            Ordering::Less => Self::Less,
            Ordering::Equal => Self::Equal,
            Ordering::Greater => Self::Greater,
        }
    }
}

/// An exponent was constrained to fit the format.
pub const NUMKIT_STATUS_CLAMPED: u32 = 0x0001;
/// Text was malformed. Also raises `NUMKIT_STATUS_INVALID_OPERATION`.
pub const NUMKIT_STATUS_CONVERSION_SYNTAX: u32 = 0x0002;
/// A nonzero finite value was divided by zero, or the exact result is
/// infinite.
pub const NUMKIT_STATUS_DIVISION_BY_ZERO: u32 = 0x0004;
/// An integer quotient does not fit. Also raises
/// `NUMKIT_STATUS_INVALID_OPERATION`.
pub const NUMKIT_STATUS_DIVISION_IMPOSSIBLE: u32 = 0x0008;
/// Zero was divided by zero. Also raises `NUMKIT_STATUS_INVALID_OPERATION`.
pub const NUMKIT_STATUS_DIVISION_UNDEFINED: u32 = 0x0010;
/// The result differs from the mathematical value.
pub const NUMKIT_STATUS_INEXACT: u32 = 0x0020;
/// An operand is outside the domain of the operation.
pub const NUMKIT_STATUS_INVALID_OPERATION: u32 = 0x0040;
/// The rounded magnitude exceeds the finite range.
pub const NUMKIT_STATUS_OVERFLOW: u32 = 0x0080;
/// Digits were discarded, possibly only zeros.
pub const NUMKIT_STATUS_ROUNDED: u32 = 0x0100;
/// The result was below the normal range before rounding.
pub const NUMKIT_STATUS_SUBNORMAL: u32 = 0x0200;
/// The result is subnormal and inexact.
pub const NUMKIT_STATUS_UNDERFLOW: u32 = 0x0400;
/// The working precision could not decide the rounding. The result is a NaN.
pub const NUMKIT_STATUS_INSUFFICIENT_STORAGE: u32 = 0x0800;
/// The rounding mode is not one of the `numkit_rounding` values. Also raises
/// `NUMKIT_STATUS_INVALID_OPERATION`.
pub const NUMKIT_STATUS_INVALID_CONTEXT: u32 = 0x1000;
/// Reserved for simplified arithmetic. No function here raises it.
pub const NUMKIT_STATUS_LOST_DIGITS: u32 = 0x2000;
/// A defect in numkit was contained and the result is a NaN. Please
/// report it.
pub const NUMKIT_STATUS_INTERNAL: u32 = 0x8000_0000_u32;

/// Translate each condition to its published bit.
pub fn status_bits(status: Status) -> u32 {
    [
        (Status::CLAMPED, NUMKIT_STATUS_CLAMPED),
        (Status::CONVERSION_SYNTAX, NUMKIT_STATUS_CONVERSION_SYNTAX),
        (Status::DIVISION_BY_ZERO, NUMKIT_STATUS_DIVISION_BY_ZERO),
        (
            Status::DIVISION_IMPOSSIBLE,
            NUMKIT_STATUS_DIVISION_IMPOSSIBLE,
        ),
        (Status::DIVISION_UNDEFINED, NUMKIT_STATUS_DIVISION_UNDEFINED),
        (Status::INEXACT, NUMKIT_STATUS_INEXACT),
        (Status::INVALID_OPERATION, NUMKIT_STATUS_INVALID_OPERATION),
        (Status::OVERFLOW, NUMKIT_STATUS_OVERFLOW),
        (Status::ROUNDED, NUMKIT_STATUS_ROUNDED),
        (Status::SUBNORMAL, NUMKIT_STATUS_SUBNORMAL),
        (Status::UNDERFLOW, NUMKIT_STATUS_UNDERFLOW),
        (
            Status::INSUFFICIENT_STORAGE,
            NUMKIT_STATUS_INSUFFICIENT_STORAGE,
        ),
        (Status::INVALID_CONTEXT, NUMKIT_STATUS_INVALID_CONTEXT),
        (Status::LOST_DIGITS, NUMKIT_STATUS_LOST_DIGITS),
    ]
    .into_iter()
    .filter(|(condition, _)| status.contains(*condition))
    .fold(0, |bits, (_, bit)| bits | bit)
}

/// Bytes that hold any formatted decimal32, including the terminator.
pub const NUMKIT_BID32_TEXT_SIZE: usize = 16;
/// Bytes that hold any formatted decimal64, including the terminator.
pub const NUMKIT_BID64_TEXT_SIZE: usize = 25;
/// Bytes that hold any formatted decimal128, including the terminator.
pub const NUMKIT_BID128_TEXT_SIZE: usize = 43;
/// Bytes that hold any formatted `numkit_scaled128`, including the
/// terminator.
pub const NUMKIT_SCALED128_TEXT_SIZE: usize = 54;

/// Largest precision of a `numkit_decimal` operation.
pub const NUMKIT_MAX_PRECISION: u32 = 10_000_000;
