//! Bit-preserving migration across the entire shared scale range.
#![cfg(feature = "rust_decimal")]

use numkit::DotNetDecimal;
use numkit_migrate::{from_rust_decimal, to_rust_decimal};
use rust_decimal::Decimal;

#[test]
fn all_scales_and_signs() -> Result<(), numkit::ConversionError> {
    for scale in 0..=28 {
        for negative in [false, true] {
            for coefficient in [
                0,
                1,
                10,
                1234500,
                1 << 32,
                1 << 64,
                1 << 95,
                0x0012_3456_abcd_ef01_9876_5432,
                DotNetDecimal::MAX_COEFFICIENT,
            ] {
                let expected = DotNetDecimal::new(negative, coefficient, scale)?;
                let magnitude = coefficient as i128;
                let signed = if negative { -magnitude } else { magnitude };
                let mut other = Decimal::from_i128_with_scale(signed, u32::from(scale));
                other.set_sign_negative(negative);
                let got = from_rust_decimal(other)?;
                assert_eq!(got.to_bits(), expected.to_bits());
                assert_eq!(to_rust_decimal(expected).serialize(), other.serialize());
                assert_eq!(to_rust_decimal(got).is_sign_negative(), negative);
            }
        }
    }
    Ok(())
}
