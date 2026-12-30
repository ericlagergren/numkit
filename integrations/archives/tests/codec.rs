//! Numeric invariants apply regardless of container.
use numkit::{
    Bid32, BigInt, BigUint, Compact64, Decimal, DotNetDecimal, Dpd64, Fixed32, Fixed64, Fixed256,
    Numeric, Rational, Rational32, Rational64, Rational128, Rational256, Scaled128,
};
use numkit_archives::{Num, Number};

type Test = Result<(), Box<dyn std::error::Error>>;

fn round_trip<T: Number>(value: T) -> Test {
    let bytes = Num(value).to_bytes()?;
    assert_eq!(Num::<T>::from_bytes(&bytes)?.to_bytes()?, bytes);
    Ok(())
}

#[test]
fn raw_fields_and_cohorts() -> Test {
    let x = Dpd64::from_bits(Dpd64::ONE.to_bits() | 0x3ff);
    assert!(!x.is_canonical());
    assert_eq!(Num(x).to_bytes()?, x.to_be_bytes());
    round_trip(x)?;
    assert_eq!(Num(Bid32::ONE).to_bytes()?, [0x32, 0x80, 0, 1]);
    round_trip(Compact64::MIN)?;
    round_trip("-0.00".parse::<DotNetDecimal>()?)?;
    round_trip(Numeric::<76, -1>::MAX)?;
    round_trip(Fixed256::<{ i16::MIN }>::MIN)?;
    round_trip(Scaled128::new(i128::MIN, i32::MIN))?;
    for text in ["-0.00", "1.000", "-Infinity", "sNaN7", "-NaN123"] {
        let x: Decimal = text.parse()?;
        let y = Num::<Decimal>::from_bytes(&Num(x.clone()).to_bytes()?)?.0;
        assert!(x.total_cmp(&y).is_eq());
    }
    Ok(())
}

#[test]
fn rational_widths_and_long_header() -> Test {
    let bytes = [0x81, 2, 3];
    assert_eq!(
        Num::<Rational32>::from_bytes(&bytes)?.0,
        Rational32::new(-2, 3)?
    );
    assert_eq!(Num::<Rational64>::from_bytes(&bytes)?.to_bytes()?, bytes);
    assert_eq!(Num::<Rational128>::from_bytes(&bytes)?.to_bytes()?, bytes);
    assert_eq!(Num::<Rational256>::from_bytes(&bytes)?.to_bytes()?, bytes);
    assert_eq!(Num::<Rational>::from_bytes(&bytes)?.to_bytes()?, bytes);
    let big = Rational::from_ratio(BigInt::from(-1) << 1024usize, BigUint::from(3u8))?;
    let data = Num(big.clone()).to_bytes()?;
    assert_eq!(&data[..10], &[255, 0, 0, 0, 0, 0, 0, 0, 129, 1]);
    assert_eq!(Num::<Rational>::from_bytes(&data)?.0, big);
    assert!(Num::<Rational256>::from_bytes(&data).is_err());
    round_trip(Rational32::new(i32::MIN, u32::MAX)?)?;
    round_trip(Rational256::new(Fixed256::MIN, [u64::MAX; 4])?)
}

#[test]
fn invalid_payloads() -> Test {
    for bytes in [
        &[0x80, 1][..],
        &[0, 3],
        &[1, 1, 0],
        &[0x81, 4, 6],
        &[1, 0, 1],
        &[0x7f, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2],
    ] {
        assert!(Num::<Rational32>::from_bytes(bytes).is_err());
        assert!(Num::<Rational>::from_bytes(bytes).is_err());
    }
    for bytes in [
        &[0x40][..],
        &[1, 0],
        &[0, 0],
        &[0x10, 1],
        &[0x21, 0xff],
        &[8, 0xff],
    ] {
        assert!(Num::<Decimal>::from_bytes(bytes).is_err());
    }
    assert!(Num::<DotNetDecimal>::from_bytes(&[255; 16]).is_err());
    assert!(Num::<Bid32>::from_bytes(&[1, 2, 3]).is_err());
    // Even a lossless scale change would produce a distinct representation.
    let cents = Num(Fixed64::<2>::from_raw(1230)).to_bytes()?;
    assert!(Num::<Fixed32<1>>::from_bytes(&cents).is_err());
    assert!(Num::<Fixed32<2>>::from_bytes(&cents).is_ok());
    assert!(Num::<Fixed32<0>>::from_bytes(&[0x80]).is_err());
    Ok(())
}

#[test]
fn large_arbitrary_precision_payloads() -> Test {
    assert_eq!(Decimal::MAX_BYTES, None);
    assert_eq!(Rational::MAX_BYTES, None);
    assert_eq!(Rational32::MAX_BYTES, Some(9));
    assert_eq!(Bid32::MAX_BYTES, Some(4));

    let big_rational =
        Rational::from_ratio(BigInt::from(1) << 68_000_000usize, BigUint::from(3u8))?;
    let rational_bytes = Num(big_rational.clone()).to_bytes()?;
    assert!(rational_bytes.len() > 8 * 1024 * 1024);
    assert_eq!(
        Num::<Rational>::from_bytes(&rational_bytes)?.0,
        big_rational
    );
    Ok(())
}

#[test]
#[ignore = "slow in debug mode; run with --release -- --ignored"]
fn large_decimal_payload() -> Test {
    let big_decimal = Decimal::from(BigUint::from(1u8) << 34_000_000usize);
    let decimal_bytes = Num(big_decimal.clone()).to_bytes()?;
    assert!(decimal_bytes.len() > 4_152_420);
    assert_eq!(Num::<Decimal>::from_bytes(&decimal_bytes)?.0, big_decimal);
    Ok(())
}
