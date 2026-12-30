//! Interoperability with Borsh's own field and struct codecs.
#![cfg(feature = "borsh")]

use std::io::Cursor;

use borsh::{BorshDeserialize, BorshSerialize, from_slice, to_vec};
use numkit::{BigInt, BigUint, Decimal, Fixed64, Rational, Rational32};
use numkit_archives::{Num, Number};

type Test = Result<(), Box<dyn std::error::Error>>;

#[derive(Debug, PartialEq, BorshSerialize, BorshDeserialize)]
struct Position {
    price: Num<Fixed64<2>>,
    weight: Num<Rational32>,
    active: bool,
}

#[test]
fn golden_record() -> Test {
    let row = Position {
        price: Num(Fixed64::from_raw(12345)),
        weight: Num(Rational32::new(-2, 3)?),
        active: true,
    };
    let bytes = [4, 0, 0, 0, 1, 0xfe, 0x30, 0x39, 3, 0, 0, 0, 0x81, 2, 3, 1];
    assert_eq!(to_vec(&row)?, bytes);
    assert_eq!(from_slice::<Position>(&bytes)?, row);
    let (price, weight, active) = from_slice::<(Vec<u8>, Vec<u8>, bool)>(&bytes)?;
    assert_eq!(price, row.price.to_bytes()?);
    assert_eq!(weight, row.weight.to_bytes()?);
    assert!(active);
    for n in 0..bytes.len() {
        assert!(from_slice::<Position>(&bytes[..n]).is_err());
    }
    let mut corrupt = bytes;
    corrupt[14] = 4;
    assert!(from_slice::<Position>(&corrupt).is_err());
    Ok(())
}

#[test]
fn cross_width_and_invalid_headers() -> Test {
    let x = Num(Rational::new(-2, 3)?);
    let mut bytes = to_vec(&x)?;
    assert_eq!(
        from_slice::<Num<Rational32>>(&bytes)?.0,
        Rational32::new(-2, 3)?
    );
    bytes.push(0);
    assert!(from_slice::<Num<Rational>>(&bytes).is_err());
    let negative_zero = Num("-0.00".parse::<Decimal>()?);
    assert_eq!(to_vec(&negative_zero)?, [2, 0, 0, 0, 0x81, 0xfe]);
    assert!(from_slice::<Num<Decimal>>(&[1, 0, 0, 0, 0x40]).is_err());
    let max = Rational32::MAX_BYTES.ok_or("expected Rational32 bound")?;
    for size in [max as u32 + 1, u32::MAX] {
        let mut reader = Cursor::new([size.to_le_bytes(), [0; 4]].concat());
        assert!(Num::<Rational32>::deserialize_reader(&mut reader).is_err());
        assert_eq!(reader.position(), 4);
    }
    for size in [100_000_000_u32, u32::MAX] {
        let truncated = [size.to_le_bytes(), [0; 4]].concat();
        assert!(Num::<Rational>::deserialize_reader(&mut Cursor::new(&truncated)).is_err());
        assert!(Num::<Decimal>::deserialize_reader(&mut Cursor::new(&truncated)).is_err());
    }
    Ok(())
}

#[test]
fn large_arbitrary_precision_round_trips() -> Test {
    assert_eq!(Decimal::MAX_BYTES, None);
    assert_eq!(Rational::MAX_BYTES, None);

    let big_rational =
        Rational::from_ratio(BigInt::from(1) << 68_000_000usize, BigUint::from(3u8))?;
    let rational_bytes = to_vec(&Num(big_rational.clone()))?;
    assert!(rational_bytes.len() > 8 * 1024 * 1024 + 4);
    assert_eq!(
        from_slice::<Num<Rational>>(&rational_bytes)?.0,
        big_rational
    );

    let decimal = Decimal::from(BigUint::from(1u8) << 300usize);
    let decimal_bytes = to_vec(&Num(decimal.clone()))?;
    assert_eq!(from_slice::<Num<Decimal>>(&decimal_bytes)?.0, decimal);
    Ok(())
}
