//! Large coefficients, scale conversion and fixed decimal rounding.
#![cfg(feature = "alloc")]

use core::hash::{Hash, Hasher};
use std::collections::hash_map::DefaultHasher;

use numkit::{
    BigFixed, BigInt, Context,
    ConversionError::{DivisionByZero, Inexact, Invalid, NonFinite, Range},
    Decimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256,
    Rounding::{
        Ceiling, Down, Floor, HalfCeiling, HalfDown, HalfEven, HalfFloor, HalfUp, Up, ZeroFiveUp,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Cents = BigFixed<2>;

fn hash(x: &Cents) -> u64 {
    let mut state = DefaultHasher::new();
    x.hash(&mut state);
    state.finish()
}

#[test]
fn canonical_keys_and_quantum() -> Test {
    assert_eq!(Cents::SCALE, 2);
    assert_eq!(Cents::default(), Cents::ZERO);
    let amount = Cents::from_i128(-123);
    for s in ["-1.230", "-123e-2", "-1.23"] {
        let x = s.parse::<Cents>()?;
        assert_eq!(x, amount);
        assert_eq!(hash(&x), hash(&amount));
        assert_eq!(x.to_string(), "-1.23");
        assert!(x < Cents::ZERO);
    }
    for x in [
        "-0.00".parse::<Cents>()?,
        Cents::parse_round("-0.001", Ceiling)?,
        amount.checked_sub(&amount)?,
        Cents::ZERO.checked_mul_exact(&amount)?,
        Cents::ZERO.checked_div_exact(&amount)?,
    ] {
        assert_eq!(x, Cents::ZERO);
        assert_eq!(hash(&x), hash(&Cents::ZERO));
        assert_eq!(x.as_decimal().exponent(), -2);
        assert!(!x.as_decimal().is_sign_negative());
        assert_eq!(x.to_string(), "0.00");
    }
    assert_eq!(Cents::parse_quantum("-0.00"), Err(Inexact));
    assert_eq!(Cents::parse_quantum("1.230"), Err(Inexact));
    assert_eq!(Cents::parse_quantum("-1.23")?, amount);
    assert_eq!(Cents::parse_exact("1.235"), Err(Inexact));
    assert_eq!(Cents::parse_round("1.235", HalfEven)?.to_string(), "1.24");
    assert_eq!(format!("{:+08}", Cents::from_i128(5)), "+0000.05");
    assert_eq!(format!("{amount:.1}"), "-1.2");
    assert_eq!(BigFixed::<9>::from_i128(-1).to_string(), "-0.000000001");
    assert_eq!(BigFixed::<-2>::from_i128(3).to_string(), "300");
    Ok(())
}

#[test]
fn growth_and_cancellation_beyond_256_bits() -> Test {
    let a = (BigInt::from(1) << 4096usize) + 12345u32;
    let b = -(BigInt::from(1) << 2050usize) + 77u32;
    let x = Cents::from_raw(a.clone())?;
    let y = BigFixed::<-3>::from_raw(b.clone())?;
    assert_eq!(x.raw(), a);
    assert_eq!(y.raw(), b);
    let p = x.checked_mul_to::<-3, -1>(&y, HalfEven)?;
    assert_eq!(p.raw(), &a * &b);
    assert_eq!(p.checked_div_to::<-3, 2>(&y, HalfEven)?, x);
    assert_eq!(p.to_string().parse::<BigFixed<-1>>()?, p);
    let m = Cents::from_raw(-&a + 1)?;
    assert_eq!(x.checked_add(&m)?, Cents::from_i128(1));
    assert_eq!(x.checked_sub(&x)?, Cents::ZERO);
    assert_eq!(m.checked_sub(&x)?.raw(), 1 - &a * 2);
    let narrow = x.rescale_exact::<6>()?;
    assert_eq!(narrow.raw(), &a * 10_000);
    assert_eq!(narrow.rescale_exact::<2>()?, x);
    let decimal = Decimal::from(x.clone());
    assert_eq!(Cents::try_from(&decimal)?, x);
    let parsed: Cents = x.to_string().parse()?;
    assert_eq!(parsed, x);
    assert_eq!(hash(&parsed), hash(&x));
    assert_eq!(Fixed256::<2>::try_from(&x), Err(Range));
    Ok(())
}

#[test]
fn bounded_bridges() -> Test {
    macro_rules! check {
        ($($t:ident),*) => {$({
            for x in [$t::<2>::MIN, $t::<2>::ZERO, $t::<2>::MAX] {
                let big = Cents::from(x);
                assert_eq!($t::<2>::try_from(&big)?, x);
                assert_eq!(big.as_decimal(), &Decimal::from(x));
            }
        })*};
    }
    check!(Fixed32, Fixed64, Fixed96, Fixed128, Fixed256);
    let tiny = BigFixed::<3>::from_i128(1);
    assert_eq!(Fixed64::<2>::try_from(&tiny), Err(Inexact));
    assert_eq!(Fixed64::<5>::try_from(&tiny)?.raw(), 100);
    let large = Cents::from(Fixed256::<2>::MAX).checked_add(&Cents::from_i128(1))?;
    assert_eq!(large.raw(), BigInt::from(1) << 255usize);
    assert_eq!(Fixed256::<2>::try_from(&large), Err(Range));
    Ok(())
}

#[test]
fn products_quotients_and_rescaling_match_bounded_kernels() -> Test {
    let modes = [
        HalfEven,
        HalfUp,
        HalfDown,
        HalfCeiling,
        HalfFloor,
        Down,
        Up,
        Floor,
        Ceiling,
        ZeroFiveUp,
    ];
    for a in [-1005, -555, -255, -15, -1, 0, 1, 15, 255, 555, 1005] {
        let x = Fixed64::<2>::from_raw(a);
        let big = Cents::from(x);
        for mode in modes {
            assert_eq!(
                big.checked_rescale::<1>(mode)?,
                BigFixed::from(x.checked_rescale::<1>(mode)?)
            );
        }
        for b in [-200, -150, -50, -3, 0, 3, 50, 150, 200] {
            let y = Fixed64::<2>::from_raw(b);
            let rhs = Cents::from(y);
            assert_eq!(
                big.checked_mul_exact(&rhs),
                x.checked_mul_exact(y).map(Cents::from)
            );
            assert_eq!(
                big.checked_div_exact(&rhs),
                x.checked_div_exact(y).map(Cents::from)
            );
            for mode in modes {
                assert_eq!(
                    big.checked_mul(&rhs, mode)?,
                    Cents::from(x.checked_mul(y, mode)?)
                );
                assert_eq!(
                    big.checked_div(&rhs, mode),
                    x.checked_div(y, mode).map(Cents::from)
                );
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_scales_round_once() -> Test {
    let x = "3.23".parse::<Cents>()?;
    let y = "0.14".parse::<Cents>()?;
    // 0.4522 rounds to 0.5. Going through 0.45 first would give 0.4.
    assert_eq!(x.checked_mul_to::<2, 1>(&y, HalfEven)?.to_string(), "0.5");
    assert_eq!(x.checked_mul_exact(&y), Err(Inexact));
    let divisor = "0.9999".parse::<BigFixed<4>>()?;
    let z = "1.25".parse::<Cents>()?;
    assert_eq!(
        z.checked_div_to::<4, 1>(&divisor, HalfEven)?.to_string(),
        "1.3"
    );
    assert_eq!(z.checked_div_exact(&"3".parse()?), Err(Inexact));
    assert_eq!(z.checked_div(&Cents::ZERO, Up), Err(DivisionByZero));
    assert_eq!(z.rescale_exact::<1>(), Err(Inexact));
    assert_eq!(
        BigFixed::<-2>::parse_round("-250", HalfFloor)?.to_string(),
        "-300"
    );
    assert_eq!(
        BigFixed::<-2>::parse_round("-250", HalfEven)?.to_string(),
        "-200"
    );
    Ok(())
}

#[test]
fn extreme_scales_and_limits() -> Test {
    type Coarse = BigFixed<{ i16::MIN }>;
    type Fine = BigFixed<{ i16::MAX }>;
    let x = Coarse::from_i128(-1);
    let y: Fine = x.rescale_exact()?;
    assert_eq!(y.as_decimal().precision(), 65_536);
    assert_eq!(y.rescale_exact::<{ i16::MIN }>()?, x);
    assert_eq!(
        Fine::from_i128(-1).checked_rescale::<{ i16::MIN }>(Floor)?,
        x
    );

    type Z = BigFixed<0>;
    for special in [
        Decimal::NAN,
        Decimal::SNAN,
        Decimal::INFINITY,
        Decimal::NEG_INFINITY,
    ] {
        assert_eq!(Z::try_from(&special), Err(NonFinite));
    }
    assert_eq!("not-a-number".parse::<Z>(), Err(Invalid));
    assert_eq!("1e999999999999999999".parse::<Z>(), Err(Range));
    assert_eq!("1e-999999999999999999".parse::<Z>(), Err(Inexact));
    assert_eq!(
        Z::parse_round("1e-999999999999999999", Ceiling)?,
        Z::from_i128(1)
    );
    let over_10m = "9e10000000".parse::<Z>()?;
    assert_eq!(over_10m.as_decimal().precision(), 10_000_001);
    let doubled = over_10m.checked_add(&over_10m)?;
    assert_eq!(doubled, "18e10000000".parse::<Z>()?);
    assert_eq!(doubled.as_decimal().precision(), 10_000_002);
    assert_eq!(over_10m.checked_sub(&over_10m)?, Z::ZERO);
    let ten = "10".parse::<Z>()?;
    let times_ten = over_10m.checked_mul_exact(&ten)?;
    assert_eq!(times_ten.as_decimal().precision(), 10_000_002);
    assert_eq!(
        times_ten.checked_div_exact(&Z::from_i128(9))?,
        "1e10000001".parse::<Z>()?
    );
    let one = BigFixed::<1>::from_i128(10);
    assert_eq!(over_10m.checked_mul_to::<1, 0>(&one, HalfEven)?, over_10m);
    assert_eq!(
        over_10m.rescale_exact::<1>()?.as_decimal().precision(),
        10_000_002
    );
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        format!("1e{}", Context::MAX_PRECISION - 1).parse::<Z>(),
        Err(Range)
    );
    assert_eq!(
        format!("1e{}", Context::MAX_PRECISION).parse::<Z>(),
        Err(Range)
    );
    assert_eq!(
        Z::parse_round(&format!("1e{}", Context::MAX_PRECISION), Floor),
        Err(Range)
    );
    Ok(())
}
