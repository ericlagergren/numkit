//! Inherent binary input conversions work without the num-traits integration.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    Conversion::{self, Exact, Inexact},
    ConversionError::{self, NonFinite, Range},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, Rational32, Rational64, Rational128, Rational256, Scaled96, Scaled128,
    Scaled256,
};

#[test]
fn decimal_formats() {
    macro_rules! floating {
        ($($t:ty),+) => {$(
            assert_eq!(<$t>::from_f32_shortest(0.1), Ok("0.1".parse::<$t>().unwrap()));
            assert_eq!(<$t>::from_f64_shortest(-0.125), Ok("-0.125".parse::<$t>().unwrap()));
            assert_eq!(<$t>::from_f32(-0.125), Exact("-0.125".parse::<$t>().unwrap()));
            assert_eq!(<$t>::from_f64(f64::NEG_INFINITY), Exact(<$t>::NEG_INFINITY));
            assert!(matches!(<$t>::from_f64(-0.0), Exact(x) if x.is_sign_negative()));
            assert!(matches!(<$t>::from_f32(-f32::NAN), Inexact(x) if x.is_nan() && x.is_sign_negative()));
        )+};
    }
    floating!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    #[cfg(feature = "apd")]
    floating!(numkit::Decimal);

    macro_rules! fixed {
        ($($t:ty),+) => {$(
            assert_eq!(<$t>::from_f32_shortest(0.1), Ok("0.1".parse::<$t>().unwrap()));
            assert_eq!(<$t>::from_f64_shortest(-0.125), Ok("-0.125".parse::<$t>().unwrap()));
            assert_eq!(<$t>::from_f32(-0.125), Ok(Exact("-0.125".parse::<$t>().unwrap())));
            assert_eq!(<$t>::from_f64(0.5), Ok(Exact("0.5".parse::<$t>().unwrap())));
            assert_eq!(<$t>::from_f32(f32::INFINITY), Err(NonFinite));
            assert_eq!(<$t>::from_f64(f64::NAN), Err(NonFinite));
        )+};
    }
    fixed!(Fixed32<3>, Fixed64<3>, Fixed96<3>, Fixed128<3>, Fixed256<3>, Numeric<10, 3>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal);
}

#[test]
fn exactness_and_range() {
    const TENTH: Conversion<Bid64> = Bid64::from_f32(0.1);
    assert_eq!(TENTH, Inexact("0.1000000014901161".parse().unwrap()));
    assert!(Bid128::from_f32(0.1).is_exact());
    assert!(!Bid128::from_f64(0.1).is_exact());
    assert!(Bid256::from_f64(0.1).is_exact());
    assert_eq!(Bid32::from_f64(-f64::MAX), Inexact(Bid32::NEG_INFINITY));
    assert_eq!(Dpd32::from_f64(f64::from_bits(1)), Inexact(Dpd32::ZERO));
    assert_eq!(Bid32::from_f64(10_000_000.0), Exact("1e7".parse().unwrap()));

    type Cents = Fixed64<2>;
    const TIE: Result<Conversion<Cents>, ConversionError> = Cents::from_f64(0.125);
    assert_eq!(TIE, Ok(Inexact(Cents::from_raw(12))));
    assert_eq!(
        Cents::from_f64(0.125f64.next_up()),
        Ok(Inexact(Cents::from_raw(13)))
    );
    assert_eq!(Cents::from_f32(0.375), Ok(Inexact(Cents::from_raw(38))));
    assert_eq!(Cents::from_f64(-0.0), Ok(Inexact(Cents::from_raw(0))));
    assert!(matches!(DotNetDecimal::from_f64(-0.0), Ok(Exact(x)) if x.is_sign_negative()));
    assert_eq!(Cents::from_f64(f64::MAX), Err(Range));
    assert_eq!(Fixed32::<0>::from_f32(2147483648.0), Err(Range));
    assert_eq!(
        Fixed32::<0>::from_f32(-2147483648.0),
        Ok(Exact(Fixed32::from_raw(i32::MIN)))
    );
}

#[test]
fn reduced_fractions() {
    const HALF: Result<Rational32, ConversionError> = Rational32::from_f32(-0.5);
    assert_eq!(HALF, Rational32::new(-1, 2));
    assert_eq!(
        Rational32::from_f64(-2147483648.0),
        Rational32::new(i32::MIN, 1)
    );
    assert_eq!(Rational32::from_f64(2147483648.0), Err(Range));
    assert_eq!(Rational32::from_f64(0.1), Err(Range));
    assert_eq!(
        Rational64::from_f64(0.1),
        Rational64::new(3602879701896397, 1 << 55)
    );
    assert_eq!(Rational128::from_f64(f64::INFINITY), Err(NonFinite));
    assert_eq!(Rational128::from_f32(f32::from_bits(1)), Err(Range));
    assert_eq!(Rational256::from_f64(f64::from_bits(1)), Err(Range));
    for x in [f32::from_bits(1), f32::MIN_POSITIVE, -0.1, f32::MAX] {
        assert_eq!(Rational256::from_f32(x).unwrap().to_f32(), Exact(x));
    }
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn arbitrary_precision() {
    use numkit::{Decimal, DecimalUint, QuadraticSurd, Rational};

    for x in [f64::from_bits(1), f64::MIN_POSITIVE, -0.1, 0.0, f64::MAX] {
        let d = Decimal::from_f64(x);
        assert!(d.is_exact());
        assert_eq!(d.into_value().to_f64(), Exact(x));
        let r = Rational::from_f64(x).unwrap();
        assert_eq!(r.to_f64(), Exact(x));
        assert_eq!(QuadraticSurd::from_f64(x), Ok(QuadraticSurd::from(r)));
    }
    assert_ne!(Decimal::from_f32(0.1), Decimal::from_f64(0.1));
    assert_eq!(QuadraticSurd::from_f32(f32::INFINITY), Err(NonFinite));
    assert_eq!(Rational::from_f32(f32::NAN), Err(NonFinite));
    assert_eq!(DecimalUint::from_f32(-0.0), Ok(DecimalUint::new(0)));
    assert_eq!(DecimalUint::from_f64(-1.0), Err(Range));
    assert_eq!(DecimalUint::from_f64(1.5), Err(ConversionError::Inexact));
    assert_eq!(DecimalUint::from_f64(f64::NAN), Err(NonFinite));
    assert_eq!(
        DecimalUint::from_f64(f64::MAX).unwrap().to_f64(),
        Exact(f64::MAX)
    );
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn exact_coefficients_across_binary_exponents() {
    use numkit::{BigUint, Decimal, DecimalUint, Rational};

    // Exercise each binary exponent with a power of two, an odd
    // significand, and the largest significand in the binade.
    for biased in 0..2047u64 {
        for fraction in [0, 1, (1 << 52) - 1] {
            let x = f64::from_bits((biased << 52) | fraction);
            let mut m = fraction | (u64::from(biased != 0) << 52);
            let mut e = biased.max(1) as i32 - 1075;
            if m == 0 {
                continue;
            }
            while e < 0 && m.is_multiple_of(2) {
                e += 1;
                m /= 2;
            }
            let n = BigUint::from(m) << e.max(0) as usize;
            let d = BigUint::from(1u8) << (-e).max(0) as usize;
            let expected = &n * BigUint::from(5u8).pow((-e).max(0) as u32);
            let decimal = Decimal::from(-x);
            assert!(decimal.is_sign_negative());
            assert_eq!(decimal.exponent(), i64::from(e.min(0)));
            assert_eq!(decimal.coefficient(), expected);
            assert_eq!(decimal.mantissa().is_some(), expected.bits() <= 128);
            if e >= 0 {
                assert_eq!(DecimalUint::from_f64(x), Ok(DecimalUint::from(n.clone())));
            }
            let r = Rational::from_f64(-x).unwrap();
            assert_eq!(r.numerator(), -numkit::BigInt::from(n));
            assert_eq!(r.denominator(), d);
        }
    }
}

#[test]
fn directed_rounding_and_range() {
    use numkit::Rounding;
    type Cents = Fixed64<2>;
    const DOWN: Result<Conversion<Cents>, ConversionError> =
        Cents::from_f32_round(-0.125, Rounding::Floor);
    assert_eq!(DOWN, Ok(Inexact(Cents::from_raw(-13))));
    assert_eq!(
        Cents::from_f64_round(-0.125, Rounding::Ceiling),
        Ok(Inexact(Cents::from_raw(-12)))
    );
    assert_eq!(
        Cents::from_f64_round(0.1, Rounding::Ceiling),
        Ok(Inexact(Cents::from_raw(11)))
    );
    assert_eq!(Cents::from_f64_shortest(0.1), Ok(Cents::from_raw(10)));
    assert_eq!(
        Cents::from_f32_shortest(-0.0),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Cents::from_f64_shortest(0.125),
        Err(ConversionError::Inexact)
    );
    assert_eq!(Cents::from_f64_shortest(f64::MAX), Err(Range));
    assert_eq!(
        Cents::from_f64_round(f64::INFINITY, Rounding::Down),
        Err(NonFinite)
    );
    assert_eq!(
        Bid32::from_f64_shortest(1.2345678),
        Err(ConversionError::Inexact)
    );
    assert_eq!(Bid32::from_f64_shortest(f64::MAX), Err(Range));
    assert_eq!(Bid64::from_f64_shortest(f64::NAN), Err(NonFinite));
    assert_eq!(Dpd128::from_f32_shortest(f32::INFINITY), Err(NonFinite));
    assert_eq!(Dpd128::from_f32_shortest(0.1), Ok("0.1".parse().unwrap()));
    assert_ne!(
        Dpd128::from_f64_shortest(f64::from(0.1f32)),
        Dpd128::from_f32_shortest(0.1)
    );
    assert!(
        DotNetDecimal::from_f32_shortest(-0.0)
            .unwrap()
            .is_sign_negative()
    );
    for x in [f64::MAX, -f64::MAX] {
        let truncated = Bid32::from_f64_round(x, Rounding::Down);
        assert!(!truncated.is_exact());
        assert!(truncated.value().is_finite());
        assert_eq!(truncated.value().is_sign_negative(), x.is_sign_negative());
        let tiny = f64::from_bits(1).copysign(x);
        let away = Dpd32::from_f64_round(tiny, Rounding::Up);
        assert!(!away.is_exact());
        assert!(!away.value().is_zero());
        assert_eq!(away.value().is_sign_negative(), x.is_sign_negative());
    }
}

#[test]
fn shortest_round_trips() {
    // Vary both binary exponents and low significand bits. Test each
    // width directly since widening can change the shortest decimal.
    let mut word = 123u64;
    for _ in 0..4096 {
        word = word.wrapping_mul(6364136223846793005).wrapping_add(1);
        let x = f64::from_bits(word);
        if x.is_finite() {
            let got = Bid128::from_f64_shortest(x).unwrap();
            assert_eq!(got.to_f64().value().to_bits(), word);
        }
        let x = f32::from_bits(word as u32);
        if x.is_finite() {
            let got = Dpd64::from_f32_shortest(x).unwrap();
            assert_eq!(got.to_f32().value().to_bits(), x.to_bits());
        }
    }
    for x in [
        -0.0,
        0.0,
        0.1,
        -123.0,
        f64::MIN_POSITIVE,
        f64::MAX,
        f64::from_bits(1),
    ] {
        let d = Bid128::from_f64_shortest(x).unwrap();
        assert_eq!(d.to_f64().value().to_bits(), x.to_bits());
        #[cfg(feature = "apd")]
        {
            let decimal = numkit::Decimal::from_f64_shortest(x).unwrap();
            assert_eq!(decimal.to_f64().value().to_bits(), x.to_bits());
            assert_eq!(decimal, d.to_decimal());
        }
    }
}

#[cfg(feature = "apd")]
#[test]
fn modes_match_the_exact_big_coefficient() {
    use numkit::{Decimal, Rounding, Status};

    let modes = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ];
    for x in [
        0.0,
        0.1,
        0.125,
        1.2345675,
        1e-101,
        1e-90,
        1e96,
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        f64::MAX,
    ] {
        for v in [x, -x] {
            let full = Decimal::from(v);
            for mode in modes {
                let got = Bid32::from_f64_round(v, mode);
                let (reference, status) = Bid32::try_from_with_status(&full, mode).unwrap();
                assert_eq!(got.is_exact(), !status.contains(Status::INEXACT));
                assert_eq!(got.value().to_bits(), reference.to_bits(), "{v} {mode:?}");
            }
        }
    }
}
