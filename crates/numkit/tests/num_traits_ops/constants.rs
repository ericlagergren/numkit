//! Independent decimal brackets for every FloatConst method and One boundaries.

use num_traits::{ConstOne, FloatConst, FromPrimitive, Num};
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalInterchange, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding, Status,
};

/// Compare against both ends of the 90-place Arb bracket, including quantum.
fn check<T: DecimalInterchange + FloatConst + ConstOne + Num>() {
    let mut rows = include_str!("constants.txt").lines();
    for (name, value) in [
        ("E", T::E()),
        ("FRAC_1_PI", T::FRAC_1_PI()),
        ("FRAC_1_SQRT_2", T::FRAC_1_SQRT_2()),
        ("FRAC_2_PI", T::FRAC_2_PI()),
        ("FRAC_2_SQRT_PI", T::FRAC_2_SQRT_PI()),
        ("FRAC_PI_2", T::FRAC_PI_2()),
        ("FRAC_PI_3", T::FRAC_PI_3()),
        ("FRAC_PI_4", T::FRAC_PI_4()),
        ("FRAC_PI_6", T::FRAC_PI_6()),
        ("FRAC_PI_8", T::FRAC_PI_8()),
        ("LN_10", T::LN_10()),
        ("LN_2", T::LN_2()),
        ("LOG10_E", T::LOG10_E()),
        ("LOG2_E", T::LOG2_E()),
        ("PI", T::PI()),
        ("SQRT_2", T::SQRT_2()),
        ("TAU", T::TAU()),
        ("LOG10_2", T::LOG10_2()),
        ("LOG2_10", T::LOG2_10()),
    ] {
        let mut parts = rows.next().unwrap().split_ascii_whitespace();
        assert_eq!(parts.next(), Some(name));
        assert_eq!(value.precision(), T::DIGITS, "{name}");
        for _ in 0..2 {
            let (expected, flags) =
                T::parse_round(parts.next().unwrap(), Rounding::HalfEven).unwrap();
            assert_eq!(flags, Status::ROUNDED | Status::INEXACT);
            assert!(
                expected.to_bits() == value.to_bits(),
                "{name} at {} digits",
                T::DIGITS
            );
        }
        assert!(parts.next().is_none());
    }
    assert!(rows.next().is_none());

    let one = T::one();
    assert!(one.is_one());
    assert!(one.to_bits() == <T as ConstOne>::ONE.to_bits());
    assert!(one.to_bits() == <T as DecimalInterchange>::ONE.to_bits());
    for x in [
        T::MIN,
        T::MIN_POSITIVE,
        T::MIN_POSITIVE_SUBNORMAL,
        T::MAX,
        T::PI(),
        T::parse_exact("-0.000").unwrap(),
        T::parse_exact("1.00").unwrap(),
    ] {
        assert!((x * one).to_bits() == x.to_bits());
        assert!((one * x).to_bits() == x.to_bits());
    }
}

#[test]
fn all_interchange_constants() {
    check::<Bid32>();
    check::<Dpd32>();
    check::<Bid64>();
    check::<Dpd64>();
    check::<Bid96>();
    check::<Dpd96>();
    check::<Bid128>();
    check::<Dpd128>();
    check::<Bid256>();
    check::<Dpd256>();
}

/// Fixed-scale families cannot guarantee a multiplicative identity.
#[test]
fn exact_unit_scale_boundaries() {
    macro_rules! edge {
        ($too_coarse:ty, $last:ty, $too_fine:ty) => {
            assert_eq!(
                <$too_coarse>::parse_exact("1"),
                Err(ConversionError::Inexact)
            );
            assert_eq!(<$too_coarse>::from_i64(1), None);
            let one = <$last>::parse_exact("1").unwrap();
            assert_eq!(<$last>::from_i64(1), Some(one));
            assert_eq!(one * one, one);
            assert_eq!(<$too_fine>::parse_exact("1"), Err(ConversionError::Range));
            assert_eq!(<$too_fine>::from_i64(1), None);
        };
    }
    edge!(Fixed32<-1>, Fixed32<9>, Fixed32<10>);
    edge!(Fixed64<-1>, Fixed64<18>, Fixed64<19>);
    edge!(Fixed96<-1>, Fixed96<28>, Fixed96<29>);
    edge!(Fixed128<-1>, Fixed128<38>, Fixed128<39>);
    edge!(Fixed256<-1>, Fixed256<76>, Fixed256<77>);
    edge!(Numeric<1, -1>, Numeric<1, 0>, Numeric<1, 1>);
    edge!(Numeric<76, -1>, Numeric<76, 75>, Numeric<76, 76>);
}
