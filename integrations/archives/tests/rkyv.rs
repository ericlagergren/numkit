//! Real rkyv consumers and numeric validation after structural checks.
#![cfg(feature = "rkyv")]

use numkit::{BigInt, BigUint, Decimal, Dpd64, Fixed64, Rational, Rational32};
use numkit_archives::{Num, Number};
use rkyv::{
    Archive, Archived, Deserialize, Serialize, access, deserialize, from_bytes, rancor::Error,
    to_bytes,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[derive(Archive, Serialize, Deserialize)]
struct Record {
    price: Num<Fixed64<2>>,
    weights: Vec<Num<Rational32>>,
    note: Option<Num<Decimal>>,
}

#[test]
fn access_record_and_decode_fields() -> Test {
    let row = Record {
        price: Num(Fixed64::from_raw(12345)),
        weights: vec![Num(Rational32::new(-2, 3)?), Num(Rational32::ZERO)],
        note: Some(Num("-sNaN7".parse()?)),
    };
    let bytes = to_bytes::<Error>(&row)?;
    let raw = access::<ArchivedRecord, Error>(&bytes)?;
    assert_eq!(raw.price.as_slice(), &[1, 0xfe, 0x30, 0x39]);
    assert_eq!(raw.weights[0].as_slice(), &[0x81, 2, 3]);
    let weight: Num<Rational> = deserialize::<_, Error>(&raw.weights[0])?;
    assert_eq!(weight.0, Rational::new(-2, 3)?);
    let value = from_bytes::<Record, Error>(&bytes)?;
    assert_eq!(value.price, row.price);
    assert_eq!(value.weights, row.weights);
    assert!(
        value
            .note
            .unwrap()
            .0
            .total_cmp(&row.note.unwrap().0)
            .is_eq()
    );
    Ok(())
}

#[test]
fn golden_root_and_bounds() -> Test {
    let amount = Num(Fixed64::<2>::from_raw(12345));
    let mut bytes = to_bytes::<Error>(&amount)?;
    // Four payload bytes, pointer back by four bytes and a u32 count.
    assert_eq!(
        &bytes[..],
        &[1, 0xfe, 0x30, 0x39, 252, 255, 255, 255, 4, 0, 0, 0]
    );
    assert_eq!(from_bytes::<Num<Fixed64<2>>, Error>(&bytes)?, amount);
    let original = bytes.clone();
    bytes[4..8].copy_from_slice(&i32::MIN.to_le_bytes());
    assert!(from_bytes::<Num<Fixed64<2>>, Error>(&bytes).is_err());
    bytes.copy_from_slice(&original);
    bytes[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(from_bytes::<Num<Fixed64<2>>, Error>(&bytes).is_err());
    assert!(from_bytes::<Num<Rational>, Error>(&bytes).is_err());
    assert!(from_bytes::<Num<Decimal>, Error>(&bytes).is_err());
    assert!(from_bytes::<Num<Fixed64<2>>, Error>(&original[..7]).is_err());
    Ok(())
}

#[test]
fn structural_validity_is_insufficient() -> Test {
    let max = Rational32::MAX_BYTES.ok_or("expected Rational32 bound")?;
    let invalid = [
        vec![0x81, 4, 6], // unreduced fraction
        vec![0x80, 1],    // negative zero
        vec![1, 1, 0],    // zero denominator
        vec![1; max + 1],
    ];
    for payload in invalid {
        let bytes = to_bytes::<Error>(&payload)?;
        let raw = access::<Archived<Num<Rational32>>, Error>(&bytes)?;
        assert_eq!(raw.as_slice(), payload);
        assert!(deserialize::<Num<Rational32>, Error>(raw).is_err());
        assert!(from_bytes::<Num<Rational32>, Error>(&bytes).is_err());
    }
    let mut bytes = to_bytes::<Error>(&Num("-0.00".parse::<Decimal>()?))?;
    assert_eq!(
        from_bytes::<Num<Decimal>, Error>(&bytes)?.0.to_string(),
        "-0.00"
    );
    bytes[0] |= 0x40;
    assert!(from_bytes::<Num<Decimal>, Error>(&bytes).is_err());
    Ok(())
}

#[test]
fn archive_preserves_raw_words() -> Test {
    let x = Dpd64::from_bits(Dpd64::ONE.to_bits() | 0x3ff);
    let bytes = to_bytes::<Error>(&Num(x))?;
    let raw = access::<Archived<Num<Dpd64>>, Error>(&bytes)?;
    assert_eq!(raw.as_slice(), x.to_be_bytes());
    assert_eq!(
        from_bytes::<Num<Dpd64>, Error>(&bytes)?.0.to_bits(),
        x.to_bits()
    );
    Ok(())
}

#[test]
fn large_arbitrary_precision_round_trips() -> Test {
    assert_eq!(Decimal::MAX_BYTES, None);
    assert_eq!(Rational::MAX_BYTES, None);

    let big_rational =
        Rational::from_ratio(BigInt::from(1) << 68_000_000usize, BigUint::from(3u8))?;
    let rational_bytes = to_bytes::<Error>(&Num(big_rational.clone()))?;
    assert!(rational_bytes.len() > 8 * 1024 * 1024);
    assert_eq!(
        from_bytes::<Num<Rational>, Error>(&rational_bytes)?.0,
        big_rational
    );

    let decimal = Decimal::from(BigUint::from(1u8) << 300usize);
    let decimal_bytes = to_bytes::<Error>(&Num(decimal.clone()))?;
    assert_eq!(
        from_bytes::<Num<Decimal>, Error>(&decimal_bytes)?.0,
        decimal
    );
    Ok(())
}
