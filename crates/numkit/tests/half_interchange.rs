//! Exact round trips, midpoint selection and range boundaries at 16 bits.
use core::cmp::Ordering::{self, Equal, Greater, Less};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Conversion, ConversionError, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, HalfFormat,
    HalfFormat::{BFloat16, Binary16},
    Numeric, Rational32, Rational64, Rational128, Rational256, Rounding, Scaled96, Scaled128,
    Scaled256,
};

/// Evaluate the mathematical value in binary64, independently of the
/// widening implementation. Every finite input fits exactly.
fn reference(bits: u16, format: HalfFormat) -> f64 {
    let (width, bias) = match format {
        Binary16 => (10, 15),
        BFloat16 => (7, 127),
    };
    let sign = if bits & 0x8000 == 0 { 1.0 } else { -1.0 };
    let fraction = f64::from(bits & ((1 << width) - 1)) / 2.0_f64.powi(width);
    let exp = i32::from((bits & 0x7fff) >> width);
    sign * if exp == 0 {
        fraction * 2.0_f64.powi(1 - bias)
    } else if exp == 2 * bias + 1 {
        if fraction == 0.0 {
            f64::INFINITY
        } else {
            f64::NAN
        }
    } else {
        (1.0 + fraction) * 2.0_f64.powi(exp - bias)
    }
}

#[test]
fn all_encodings_widen_and_round_trip() -> Result<(), ConversionError> {
    for format in [Binary16, BFloat16] {
        for bits in 0..=u16::MAX {
            let x = reference(bits, format);
            let y = format.to_f32(bits);
            let decimal = Bid128::from_half_bits(bits, format);
            if x.is_nan() {
                assert!(y.is_nan());
                assert_eq!(y.is_sign_negative(), bits >= 0x8000);
                let quiet = match format {
                    Binary16 => 0x7e00,
                    BFloat16 => 0x7fc0,
                } | (bits & 0x8000);
                assert!(!decimal.is_exact());
                assert_eq!(
                    decimal.value().to_half_bits(format),
                    Conversion::Inexact(quiet)
                );
                assert_eq!(
                    decimal.value().to_half_bits_round(format, Rounding::Floor),
                    (quiet, None)
                );
                continue;
            }
            assert_eq!(f64::from(y).to_bits(), x.to_bits());
            // The decimal may be inexact, but still distinguishes every
            // representable input from both of its neighbors.
            assert_eq!(decimal.value().to_half_bits(format).value(), bits);
            if x.is_finite() {
                let ratio = Rational256::from_half_bits(bits, format)?;
                let expected = if x == 0.0 { 0 } else { bits };
                assert_eq!(ratio.to_half_bits(format), Conversion::Exact(expected));
            } else {
                assert!(decimal.is_exact());
                assert_eq!(
                    decimal.value().to_half_bits_round(format, Rounding::Down),
                    (bits, Some(Equal))
                );
            }
        }
    }
    Ok(())
}

#[test]
fn all_rounding_modes_at_signed_midpoints() -> Result<(), ConversionError> {
    for (format, one, normal, max, beyond) in [
        (Binary16, 0x3c00, 0x0400, 0x7bff, 16),
        (BFloat16, 0x3f80, 0x0080, 0x7f7f, 128),
    ] {
        for lower in [0, 1, normal - 1, normal, one - 1, one, one + 1, max] {
            let upper = if lower == max {
                2.0_f64.powi(beyond)
            } else {
                reference(lower + 1, format)
            };
            let midpoint = (reference(lower, format) + upper) / 2.0;
            for negative in [false, true] {
                let x = if negative { -midpoint } else { midpoint };
                let ratio = Rational256::from_f64(x)?;
                for (mode, increase) in [
                    (Rounding::HalfEven, lower & 1 != 0),
                    (Rounding::HalfUp, true),
                    (Rounding::HalfDown, false),
                    (Rounding::HalfCeiling, !negative),
                    (Rounding::HalfFloor, negative),
                    (Rounding::Up, true),
                    (Rounding::Down, false),
                    (Rounding::Ceiling, !negative),
                    (Rounding::Floor, negative),
                    (Rounding::ZeroFiveUp, lower & 1 == 0),
                ] {
                    let bits = (lower + u16::from(increase)) | (u16::from(negative) << 15);
                    let order = if increase == negative { Less } else { Greater };
                    assert_eq!(ratio.to_half_bits_round(format, mode), (bits, order));
                    #[cfg(all(feature = "apd", feature = "apr"))]
                    {
                        let d = numkit::Decimal::from_f64(x).into_value();
                        assert_eq!(d.to_half_bits_round(format, mode), (bits, Some(order)));
                        let r = numkit::Rational::from_f64(x)?;
                        assert_eq!(r.to_half_bits_round(format, mode), (bits, order));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn bounded_formats_and_constant_evaluation() -> Result<(), Box<dyn std::error::Error>> {
    const RESULT: (u16, Option<Ordering>) =
        Fixed32::<1>::from_raw(-1).to_half_bits_round(Binary16, Rounding::Floor);
    const ONE: Conversion<Bid64> = Bid64::from_half_bits(0x3f80, BFloat16);
    assert_eq!(ONE, Conversion::Exact(Bid64::ONE));
    assert_eq!(RESULT, (0xae67, Some(Less)));
    macro_rules! check {
        ($($t:ty),+) => {$(
            let d=<$t>::parse_exact("-0.1")?;
            assert_eq!(d.to_half_bits_round(Binary16,Rounding::Floor),RESULT);
            assert_eq!(d.to_half_bits(BFloat16), Conversion::Inexact(0xbdcd));
        )+};
    }
    check!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,Fixed32<1>,Fixed64<1>,Fixed96<1>,Fixed128<1>,Fixed256<1>,Numeric<9,1>,Scaled96,Scaled128,Scaled256,Compact64,DotNetDecimal);
    assert_eq!(
        Fixed64::<0>::from_half_bits_round(0x3800, Binary16, Rounding::HalfUp)?,
        Conversion::Inexact(Fixed64::from_raw(1))
    );
    assert_eq!(
        Fixed64::<1>::from_half_bits(0x7c00, Binary16),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        Rational32::from_half_bits(1, BFloat16),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Rational64::from_half_bits(0x3800, Binary16)?,
        Rational64::new(1, 2)?
    );
    assert_eq!(
        Rational128::from_half_bits(0xff80, BFloat16),
        Err(ConversionError::NonFinite)
    );
    Ok(())
}

#[test]
fn direct_conversion_preserves_distance_to_midpoint() -> Result<(), Box<dyn std::error::Error>> {
    for (format, s, one) in [
        (Binary16, "1.000488281250000000000000000000001", 0x3c00),
        (BFloat16, "1.003906250000000000000000000000001", 0x3f80),
    ] {
        let x = Bid128::parse_exact(s)?;
        assert_eq!(x.to_half_bits(format), Conversion::Inexact(one + 1));
        let via_f64 = Bid128::from_f64(x.to_f64().value()).value();
        assert_eq!(via_f64.to_half_bits(format), Conversion::Inexact(one));
    }
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn promoted_decimal_and_rational_sticky_bits() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Decimal, Rational};
    for (format, s, one) in [
        (Binary16, "1.00048828125", 0x3c00),
        (BFloat16, "1.00390625", 0x3f80),
    ] {
        let x = format!("{s}{}1", "0".repeat(800)).parse::<Decimal>()?;
        assert_eq!(x.to_half_bits(format), Conversion::Inexact(one + 1));
        assert_eq!(
            x.to_rational()?
                .to_half_bits_round(format, Rounding::HalfEven),
            (one + 1, Greater)
        );
        for bits in [0, 1, one, one + 1, 0x8000, 0x8001] {
            let d = Decimal::from_half_bits(bits, format);
            assert!(d.is_exact());
            assert_eq!(d.into_value().to_half_bits(format), Conversion::Exact(bits));
            let q = Rational::from_half_bits(bits, format)?;
            assert_eq!(
                q.to_half_bits(format),
                Conversion::Exact(if bits == 0x8000 { 0 } else { bits })
            );
        }
    }
    Ok(())
}

#[test]
fn every_finite_positive_gap_breaks_ties_to_even() -> Result<(), ConversionError> {
    for (format, max) in [(Binary16, 0x7bff), (BFloat16, 0x7f7f)] {
        for lo in 0..max {
            let x = (reference(lo, format) + reference(lo + 1, format)) * 0.5;
            let ratio = Rational256::from_f64(x)?;
            let want = lo + (lo & 1);
            assert_eq!(ratio.to_half_bits(format), Conversion::Inexact(want));
            let order = if lo == want { Less } else { Greater };
            assert_eq!(
                ratio.to_half_bits_round(format, Rounding::HalfEven),
                (want, order)
            );
        }
    }
    Ok(())
}
