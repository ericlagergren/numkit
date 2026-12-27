//! Pointer-free C interface for BID decimal64 text and arithmetic.
//!
//! All exported arguments are integers or initialized bytes passed by
//! value. No Rust layout, reference, pointer or enum crosses the boundary.
//! The only unsafe attributes are the names exported to the linker.

use std::io::Write;

use numkit::{Bid64, ConversionError, Rounding, Status};

/// The operation returned a decimal value. Inspect flags for IEEE conditions.
pub const NUMKIT_VALUE_OK: u8 = 0;
/// Unknown rounding mode.
pub const NUMKIT_VALUE_BAD_MODE: u8 = 1;
/// Missing terminator, malformed decimal or unsupported diagnostic.
pub const NUMKIT_VALUE_BAD_TEXT: u8 = 2;
/// Exact parsing would change the value or exponent.
pub const NUMKIT_VALUE_INEXACT_INPUT: u8 = 3;
/// Exact parsing would overflow decimal64.
pub const NUMKIT_VALUE_RANGE: u8 = 4;

/// Select numkit's `HalfEven` rounding mode.
pub const NUMKIT_VALUE_ROUND_HALF_EVEN: u8 = 0;
/// Select numkit's `HalfUp` rounding mode.
pub const NUMKIT_VALUE_ROUND_HALF_UP: u8 = 1;
/// Select numkit's `HalfDown` rounding mode.
pub const NUMKIT_VALUE_ROUND_HALF_DOWN: u8 = 2;
/// Select numkit's `HalfCeiling` rounding mode.
pub const NUMKIT_VALUE_ROUND_HALF_CEILING: u8 = 3;
/// Select numkit's `HalfFloor` rounding mode.
pub const NUMKIT_VALUE_ROUND_HALF_FLOOR: u8 = 4;
/// Select numkit's `Down` rounding mode.
pub const NUMKIT_VALUE_ROUND_DOWN: u8 = 5;
/// Select numkit's `Up` rounding mode.
pub const NUMKIT_VALUE_ROUND_UP: u8 = 6;
/// Select numkit's `Ceiling` rounding mode.
pub const NUMKIT_VALUE_ROUND_CEILING: u8 = 7;
/// Select numkit's `Floor` rounding mode.
pub const NUMKIT_VALUE_ROUND_FLOOR: u8 = 8;
/// Select numkit's `ZeroFiveUp` rounding mode.
pub const NUMKIT_VALUE_ROUND_ZERO_FIVE_UP: u8 = 9;

/// The numkit `CLAMPED` condition.
pub const NUMKIT_VALUE_STATUS_CLAMPED: u16 = 1;
/// The numkit `CONVERSION_SYNTAX` condition.
pub const NUMKIT_VALUE_STATUS_CONVERSION_SYNTAX: u16 = 2;
/// The numkit `DIVISION_BY_ZERO` condition.
pub const NUMKIT_VALUE_STATUS_DIVISION_BY_ZERO: u16 = 4;
/// The numkit `DIVISION_IMPOSSIBLE` condition.
pub const NUMKIT_VALUE_STATUS_DIVISION_IMPOSSIBLE: u16 = 8;
/// The numkit `DIVISION_UNDEFINED` condition.
pub const NUMKIT_VALUE_STATUS_DIVISION_UNDEFINED: u16 = 16;
/// The numkit `INEXACT` condition.
pub const NUMKIT_VALUE_STATUS_INEXACT: u16 = 32;
/// The numkit `INVALID_OPERATION` condition.
pub const NUMKIT_VALUE_STATUS_INVALID_OPERATION: u16 = 64;
/// The numkit `OVERFLOW` condition.
pub const NUMKIT_VALUE_STATUS_OVERFLOW: u16 = 128;
/// The numkit `ROUNDED` condition.
pub const NUMKIT_VALUE_STATUS_ROUNDED: u16 = 256;
/// The numkit `SUBNORMAL` condition.
pub const NUMKIT_VALUE_STATUS_SUBNORMAL: u16 = 512;
/// The numkit `UNDERFLOW` condition.
pub const NUMKIT_VALUE_STATUS_UNDERFLOW: u16 = 1024;
/// The numkit `INSUFFICIENT_STORAGE` condition.
pub const NUMKIT_VALUE_STATUS_INSUFFICIENT_STORAGE: u16 = 2048;
/// The numkit `INVALID_CONTEXT` condition.
pub const NUMKIT_VALUE_STATUS_INVALID_CONTEXT: u16 = 4096;
/// The numkit `LOST_DIGITS` condition.
pub const NUMKIT_VALUE_STATUS_LOST_DIGITS: u16 = 8192;

/// A null-terminated ASCII string of up to 63 bytes plus a terminator.
/// Initialize all 64 bytes before passing this struct by value.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct NumkitBid64Text {
    /// Bytes following the first zero are ignored on input and zero on output.
    pub bytes: [u8; 64],
}

/// Result of a decimal64 conversion or arithmetic operation.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct NumkitBid64Result {
    /// BID decimal64 interchange word, valid when error is NUMKIT_VALUE_OK.
    pub bits: u64,
    /// Bitwise OR of NUMKIT_VALUE_STATUS_* conditions for this operation.
    pub flags: u16,
    /// NUMKIT_VALUE_OK or an input error code.
    pub error: u8,
    /// Reserved for future use. Always zero.
    pub reserved: [u8; 5],
}

// Translate by name rather than reading the private representation.
const CONDITIONS: &[(Status, u16)] = &[
    (Status::CLAMPED, NUMKIT_VALUE_STATUS_CLAMPED),
    (
        Status::CONVERSION_SYNTAX,
        NUMKIT_VALUE_STATUS_CONVERSION_SYNTAX,
    ),
    (
        Status::DIVISION_BY_ZERO,
        NUMKIT_VALUE_STATUS_DIVISION_BY_ZERO,
    ),
    (
        Status::DIVISION_IMPOSSIBLE,
        NUMKIT_VALUE_STATUS_DIVISION_IMPOSSIBLE,
    ),
    (
        Status::DIVISION_UNDEFINED,
        NUMKIT_VALUE_STATUS_DIVISION_UNDEFINED,
    ),
    (Status::INEXACT, NUMKIT_VALUE_STATUS_INEXACT),
    (
        Status::INVALID_OPERATION,
        NUMKIT_VALUE_STATUS_INVALID_OPERATION,
    ),
    (Status::OVERFLOW, NUMKIT_VALUE_STATUS_OVERFLOW),
    (Status::ROUNDED, NUMKIT_VALUE_STATUS_ROUNDED),
    (Status::SUBNORMAL, NUMKIT_VALUE_STATUS_SUBNORMAL),
    (Status::UNDERFLOW, NUMKIT_VALUE_STATUS_UNDERFLOW),
    (
        Status::INSUFFICIENT_STORAGE,
        NUMKIT_VALUE_STATUS_INSUFFICIENT_STORAGE,
    ),
    (Status::INVALID_CONTEXT, NUMKIT_VALUE_STATUS_INVALID_CONTEXT),
    (Status::LOST_DIGITS, NUMKIT_VALUE_STATUS_LOST_DIGITS),
];

fn mode(code: u8) -> Option<Rounding> {
    match code {
        NUMKIT_VALUE_ROUND_HALF_EVEN => Some(Rounding::HalfEven),
        NUMKIT_VALUE_ROUND_HALF_UP => Some(Rounding::HalfUp),
        NUMKIT_VALUE_ROUND_HALF_DOWN => Some(Rounding::HalfDown),
        NUMKIT_VALUE_ROUND_HALF_CEILING => Some(Rounding::HalfCeiling),
        NUMKIT_VALUE_ROUND_HALF_FLOOR => Some(Rounding::HalfFloor),
        NUMKIT_VALUE_ROUND_DOWN => Some(Rounding::Down),
        NUMKIT_VALUE_ROUND_UP => Some(Rounding::Up),
        NUMKIT_VALUE_ROUND_CEILING => Some(Rounding::Ceiling),
        NUMKIT_VALUE_ROUND_FLOOR => Some(Rounding::Floor),
        NUMKIT_VALUE_ROUND_ZERO_FIVE_UP => Some(Rounding::ZeroFiveUp),
        _ => None,
    }
}

impl NumkitBid64Text {
    fn text(&self) -> Option<&str> {
        let n = self.bytes.iter().position(|&b| b == 0)?;
        core::str::from_utf8(&self.bytes[..n]).ok()
    }
}

impl NumkitBid64Result {
    fn success((x, status): (Bid64, Status)) -> Self {
        let mut flags = 0;
        for &(condition, mask) in CONDITIONS {
            if status.contains(condition) {
                flags |= mask;
            }
        }
        Self {
            bits: x.to_bits(),
            flags,
            error: NUMKIT_VALUE_OK,
            reserved: [0; 5],
        }
    }

    fn failure(error: u8) -> Self {
        Self {
            bits: Bid64::NAN.to_bits(),
            flags: 0,
            error,
            reserved: [0; 5],
        }
    }
}

fn arithmetic(code: u8, op: impl FnOnce(Rounding) -> (Bid64, Status)) -> NumkitBid64Result {
    match mode(code) {
        Some(r) => NumkitBid64Result::success(op(r)),
        None => NumkitBid64Result::failure(NUMKIT_VALUE_BAD_MODE),
    }
}

/// Parse without changing the decimal value, sign or quantum.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_parse_exact(input: NumkitBid64Text) -> NumkitBid64Result {
    let Some(s) = input.text() else {
        return NumkitBid64Result::failure(NUMKIT_VALUE_BAD_TEXT);
    };
    match Bid64::parse_quantum(s) {
        Ok(x) => NumkitBid64Result::success((x, Status::EMPTY)),
        Err(ConversionError::Range) => NumkitBid64Result::failure(NUMKIT_VALUE_RANGE),
        Err(ConversionError::Inexact) => NumkitBid64Result::failure(NUMKIT_VALUE_INEXACT_INPUT),
        Err(_) => NumkitBid64Result::failure(NUMKIT_VALUE_BAD_TEXT),
    }
}

/// Round text once to decimal64. Validate the mode before reading the text.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_parse_round(
    input: NumkitBid64Text,
    rounding: u8,
) -> NumkitBid64Result {
    let Some(r) = mode(rounding) else {
        return NumkitBid64Result::failure(NUMKIT_VALUE_BAD_MODE);
    };
    match input.text().and_then(|s| Bid64::parse_round(s, r).ok()) {
        Some(value) => NumkitBid64Result::success(value),
        None => NumkitBid64Result::failure(NUMKIT_VALUE_BAD_TEXT),
    }
}

/// Return decimal text including the sign, stored quantum or NaN diagnostic.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_format(bits: u64) -> NumkitBid64Text {
    // Decimal64 has at most 16 digits. Its general format switches to
    // scientific notation below 1e-6. Reserve the final null explicitly.
    let mut bytes = [0; 64];
    if write!(&mut bytes[..63], "{}", Bid64::from_bits(bits)).is_err() {
        bytes.fill(0);
    }
    NumkitBid64Text { bytes }
}

/// Add a and b with the requested rounding.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_add(a: u64, b: u64, mode: u8) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(a).add_round(Bid64::from_bits(b), r)
    })
}

/// Subtract b from a with the requested rounding.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_sub(a: u64, b: u64, mode: u8) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(a).sub_round(Bid64::from_bits(b), r)
    })
}

/// Multiply a and b with the requested rounding.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_mul(a: u64, b: u64, mode: u8) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(a).mul_round(Bid64::from_bits(b), r)
    })
}

/// Divide a by b with the requested rounding.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_div(a: u64, b: u64, mode: u8) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(a).div_round(Bid64::from_bits(b), r)
    })
}

/// Compute a times b plus c with a single rounding.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_fma(a: u64, b: u64, c: u64, mode: u8) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(a).mul_add_round(Bid64::from_bits(b), Bid64::from_bits(c), r)
    })
}

/// Round to scale fractional digits. Negative scales select tens and above.
// SAFETY: This crate owns the unique numkit_value_bid64_ symbol below.
#[expect(unsafe_code, reason = "export this symbol using its C name")]
#[unsafe(no_mangle)]
pub extern "C" fn numkit_value_bid64_quantize(
    bits: u64,
    scale: i32,
    mode: u8,
) -> NumkitBid64Result {
    arithmetic(mode, |r| {
        Bid64::from_bits(bits).quantize_round(i64::from(scale), r)
    })
}

#[cfg(test)]
mod tests {
    use super::{
        Bid64, CONDITIONS, NUMKIT_VALUE_BAD_MODE, NUMKIT_VALUE_OK, NumkitBid64Result, Status,
        numkit_value_bid64_div, numkit_value_bid64_format, numkit_value_bid64_parse_exact,
        numkit_value_bid64_parse_round,
    };

    #[test]
    fn each_condition_maps_to_one_distinct_bit() {
        let mut conditions = Status::EMPTY;
        let mut masks = 0;
        for &(condition, mask) in CONDITIONS {
            assert!(!conditions.intersects(condition));
            assert!(mask.is_power_of_two());
            assert_eq!(masks & mask, 0);
            assert_eq!(
                NumkitBid64Result::success((Bid64::NAN, condition)).flags,
                mask
            );
            masks |= mask;
            conditions |= condition;
        }
        assert_eq!(conditions, Status::ALL);
        assert_eq!(
            NumkitBid64Result::success((Bid64::NAN, conditions)).flags,
            masks
        );
    }

    #[test]
    fn check_every_possible_mode_byte() {
        let text = numkit_value_bid64_format(0);
        for code in u8::MIN..=u8::MAX {
            let expected = if code < 10 {
                NUMKIT_VALUE_OK
            } else {
                NUMKIT_VALUE_BAD_MODE
            };
            assert_eq!(numkit_value_bid64_parse_round(text, code).error, expected);
            assert_eq!(numkit_value_bid64_div(0, 0, code).error, expected);
        }
    }

    #[test]
    fn text_round_trip_uses_the_canonical_word() {
        // Exercise every sign, combination field and exponent continuation
        // with zero, mixed and all-one trailing bits, including redundant BID.
        for prefix in 0..(1_u64 << 14) {
            for low in [0, 0x2_abcd_1234_5678, (1 << 50) - 1] {
                let bits = (prefix << 50) | low;
                let result = numkit_value_bid64_parse_exact(numkit_value_bid64_format(bits));
                assert_eq!(result.error, NUMKIT_VALUE_OK, "{bits:016x}");
                assert_eq!(
                    result.bits,
                    Bid64::from_bits(bits).canonical().to_bits(),
                    "{bits:016x}"
                );
            }
        }
    }
}
