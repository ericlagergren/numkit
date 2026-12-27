//! Sixteen-bit binary interchange layouts.
use super::{Conversion, Format};

/// Encoding for a raw 16-bit binary floating-point value.
///
/// Bit 15 is the sign. Use the matching byte order of your data source
/// when loading or saving the `u16`. Decimal and rational conversions
/// round directly to the requested layout, including subnormals.
///
/// ```
/// use core::cmp::Ordering;
/// use numkit::{Bid64, HalfFormat, Rounding};
/// let third = Bid64::parse_exact("0.3333333333333333")?;
/// assert_eq!(third.to_half_bits_round(HalfFormat::Binary16, Rounding::Ceiling),
///            (0x3556, Some(Ordering::Greater)));
/// let one = Bid64::from_half_bits(0x3f80, HalfFormat::BFloat16);
/// assert!(one.is_exact());
/// assert_eq!(one.value(), Bid64::ONE);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum HalfFormat {
    /// IEEE 754 binary16, with five exponent bits and ten fraction bits.
    Binary16,
    /// bfloat16, with eight exponent bits and seven fraction bits.
    BFloat16,
}

impl HalfFormat {
    /// The decimal cutoffs bound half the least subnormal and the largest
    /// finite magnitude. A binary16 midpoint can be as small as 2⁻²⁵,
    /// and a bfloat16 midpoint as small as 2⁻¹³⁴.
    pub(crate) const fn layout(self) -> Format {
        match self {
            Self::Binary16 => Format {
                fraction: 10,
                bias: 15,
                min_decimal: -8,
                max_decimal: 4,
            },
            Self::BFloat16 => Format {
                fraction: 7,
                bias: 127,
                min_decimal: -41,
                max_decimal: 38,
            },
        }
    }

    /// Widen every finite input exactly. Signed zeros and infinities keep
    /// their signs. NaNs keep the sign and payload bits in the high part
    /// of the binary32 fraction. Interpret the bit pattern before any
    /// floating-point operation if the NaN payload matters.
    pub const fn to_f32(self, bits: u16) -> f32 {
        let word = bits as u32;
        if let Self::BFloat16 = self {
            return f32::from_bits(word << 16);
        }
        let sign = (word & 0x8000) << 16;
        let exp = (word >> 10) & 31;
        let mantissa = word & 1023;
        let magnitude = match exp {
            0 if mantissa == 0 => 0,
            0 => {
                // Normalize the subnormal's leading bit into bit 10, then
                // remove the implicit bit and rebias the exponent.
                let shift = mantissa.leading_zeros() - 21;
                ((113 - shift) << 23) | (((mantissa << shift) & 1023) << 13)
            }
            31 => 0x7f80_0000 | (mantissa << 13),
            _ => ((exp + 112) << 23) | (mantissa << 13),
        };
        f32::from_bits(sign | magnitude)
    }
}

/// Apply the sign to the already rounded raw magnitude.
pub(crate) const fn signed16(negative: bool, bits: Conversion<u64>) -> Conversion<u16> {
    let sign = (negative as u16) << 15;
    match bits {
        Conversion::Exact(x) => Conversion::Exact(sign | x as u16),
        Conversion::Inexact(x) => Conversion::Inexact(sign | x as u16),
    }
}
