//! Check canonical components independently of equality on raw ratios.
#![cfg(feature = "num-rational")]

use num_bigint::BigInt;
use num_rational::BigRational;
use numkit::{ConversionError, Rational};
use numkit_migrate::{from_num_rational, to_num_rational};

#[test]
fn raw_signs_and_zero() -> Result<(), ConversionError> {
    for (n, d, reduced, positive) in [
        (12, 18, 2, 3),
        (-12, 18, -2, 3),
        (12, -18, -2, 3),
        (-12, -18, 2, 3),
        (0, -7, 0, 1),
        (i128::MIN, -2, 1_i128 << 126, 1),
        (1, i128::MIN, -1, 1_u128 << 127),
    ] {
        let raw = BigRational::new_raw(n.into(), d.into());
        let value = from_num_rational(&raw)?;
        assert_eq!(value, Rational::new(reduced, positive)?);
        assert_eq!(raw.into_raw(), (n.into(), d.into()));
        assert_eq!(
            to_num_rational(&value).into_raw(),
            (reduced.into(), positive.into())
        );
    }
    Ok(())
}

#[test]
fn zero_denominator() {
    for n in [0, 1, -1] {
        let invalid = BigRational::new_raw(n.into(), 0.into());
        assert_eq!(
            from_num_rational(&invalid),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(invalid.into_raw(), (n.into(), 0.into()));
    }
}

#[test]
fn wide_pairs_with_a_common_factor() -> Result<(), ConversionError> {
    let factor = (BigInt::from(1) << 600_usize) + 31_u32;
    // The reduced numerator and denominator are odd and differ by two.
    // Exercise word boundaries, inline values, blocks and heap storage.
    for bits in [31_usize, 32, 63, 64, 127, 128, 255, 256, 1023, 2047, 16_384] {
        let power = BigInt::from(1) << bits;
        let n = &power + 1_u32;
        let d = &power - 1_u32;
        let input = BigRational::new_raw(&n * &factor, -(&d * &factor));
        let value = from_num_rational(&input)?;
        assert!(value.is_sign_negative());
        assert!(value.numerator_limbs().eq(n.iter_u64_digits()));
        assert!(value.denominator_limbs().eq(d.iter_u64_digits()));
        let output = to_num_rational(&value);
        assert_eq!(output.into_raw(), (-n, d));
    }
    Ok(())
}
