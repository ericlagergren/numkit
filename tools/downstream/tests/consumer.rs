//! Source, numerical and wire checks using only public APIs under renamed imports.
use numbers::{
    Bid32, Bid64, ConversionError, Dpd64, Fixed64, Rational32, Rounding, Status, dec, rat,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const AMOUNT: Fixed64<2> = dec!(123.45 as Fixed64<2>);
const RATIO: Rational32 = rat!(-10 / 15 as Rational32);

#[test]
fn renamed_literals_and_exact_conversions() -> Test {
    assert_eq!(AMOUNT.raw(), 12345);
    assert_eq!(RATIO, Rational32::new(-2, 3)?);
    assert_eq!(RATIO.to_string(), "-2/3");
    assert_eq!(
        Fixed64::<2>::parse_exact("123.451"),
        Err(ConversionError::Inexact)
    );
    Ok(())
}

#[test]
fn tie_flags_quantum_and_native_words() -> Test {
    // Seven significant digits. The retained coefficient is even.
    let (x, flags) = Bid32::parse_round("1.2345665", Rounding::HalfEven)?;
    assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
    assert_eq!(x.to_bits(), ((101 - 6) << 23) | 1_234_566);
    let (up, _) = Bid32::parse_round("1.2345665", Rounding::Ceiling)?;
    assert_eq!(up.to_bits(), x.to_bits() + 1);

    let zero = Bid64::parse_exact("-0.00")?;
    assert_eq!(zero.to_bits(), 0xb180_0000_0000_0000);
    assert_eq!(zero.to_string(), "-0.00");
    let one = Dpd64::from_bits(0x2238_0000_0000_0001);
    assert_eq!(one.to_bid_bits(), 0x31c0_0000_0000_0001);
    Ok(())
}

// Run the same redundant declets through both table configurations,
// including builds without Serde or num-traits.
#[test]
fn redundant_dpd_declets() -> Test {
    let canonical = Dpd64::parse_exact("999")?;
    for declet in [0xff, 0x1ff, 0x2ff, 0x3ff] {
        let bits = 0x2238_0000_0000_0000 | declet;
        let x = Dpd64::from_bits(bits);
        assert_eq!(x.to_bits(), bits);
        assert_eq!(x.to_string(), "999");
        assert_eq!(x.canonical().to_bits(), canonical.to_bits());
        assert_eq!(x.to_bid_bits(), Bid64::parse_exact("999")?.to_bits());
    }
    Ok(())
}

#[cfg(feature = "num-traits")]
#[test]
fn checked_and_ordered_through_upstream_traits() -> Test {
    use core::cmp::Ordering;

    use num_traits::{CheckedAdd, float::TotalOrder};

    assert_eq!(CheckedAdd::checked_add(&Fixed64::<2>::MAX, &AMOUNT), None);
    let fine = Bid64::parse_exact("1.00")?;
    let coarse = Bid64::parse_exact("1.0")?;
    assert_eq!(fine, coarse);
    assert_eq!(TotalOrder::total_cmp(&fine, &coarse), Ordering::Less);
    assert_eq!(TotalOrder::total_cmp(&-fine, &-coarse), Ordering::Greater);
    Ok(())
}

#[cfg(feature = "serde")]
#[test]
fn postcard_bytes() -> Test {
    // Postcard prefixes each byte string with its length. Check both
    // directions against fixed bytes, including a redundant DPD declet.
    let mut buf = [0; 12];
    let cents = [4, 1, 0xfe, 0x30, 0x39];
    assert_eq!(postcard::to_slice(&AMOUNT, &mut buf)?, cents);
    assert_eq!(postcard::from_bytes::<Fixed64<2>>(&cents)?, AMOUNT);
    let ratio = [3, 0x81, 2, 3];
    assert_eq!(postcard::to_slice(&RATIO, &mut buf)?, ratio);
    assert_eq!(postcard::from_bytes::<Rational32>(&ratio)?, RATIO);
    assert!(postcard::from_bytes::<Rational32>(&[3, 0x81, 4, 6]).is_err());

    let raw = [8, 0x22, 0x38, 0, 0, 0, 0, 3, 0xff];
    let x: Dpd64 = postcard::from_bytes(&raw)?;
    assert_eq!(x.to_bits(), 0x2238_0000_0000_03ff);
    assert_eq!(x.to_string(), "999");
    assert_ne!(x.canonical().to_bits(), x.to_bits());
    assert_eq!(postcard::to_slice(&x, &mut buf)?, raw);
    Ok(())
}

#[cfg(all(feature = "serde", any(feature = "apd", feature = "real")))]
#[test]
fn decimal_postcard_preserves_quantum_and_diagnostics() -> Test {
    use numbers::Decimal;

    let cases: &[(&str, &[u8])] = &[
        ("-0.000", &[2, 0x81, 0xfd]),
        ("3.2500", &[4, 1, 0xfc, 0x7e, 0xf4]),
        ("-sNaN674", &[3, 0xb0, 2, 0xa2]),
    ];
    for &(text, bytes) in cases {
        let mut buf = [0; 8];
        assert_eq!(
            postcard::to_slice(&text.parse::<Decimal>()?, &mut buf)?,
            bytes
        );
        let x = postcard::from_bytes::<Decimal>(bytes)?;
        assert_eq!(x.to_string(), text);
        assert_eq!(postcard::to_slice(&x, &mut buf)?, bytes);
    }
    // A complete two-byte frame whose header asks for two exponent bytes.
    assert!(postcard::from_bytes::<Decimal>(&[2, 0x82, 0xfd]).is_err());
    Ok(())
}

#[cfg(any(feature = "alloc", feature = "std", feature = "apd", feature = "real"))]
#[test]
fn pure_alloc_splits_fixed_amount() -> Test {
    let shares = Fixed64::<2>::from_raw(100).allocate(&[1u32, 1, 1])?;
    assert_eq!(
        shares.iter().map(|s| s.raw()).collect::<Vec<_>>(),
        [34, 33, 33]
    );
    Ok(())
}

#[cfg(any(feature = "apd", feature = "real"))]
#[test]
fn rounded_value_and_deferred_trap() -> Test {
    use numbers::{Context, Decimal};

    let mut cx = Context::new(3)?.with_traps(Status::INEXACT);
    let result = cx.div(&Decimal::ONE, &Decimal::from(6));
    assert_eq!(result, Decimal::new(167, 3));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}

#[cfg(feature = "real")]
#[test]
fn shared_decimal_and_refinable_bounds() -> Test {
    use bounds::Real;
    use numbers::{Decimal, Interval};

    let root = Real::from(2).sqrt();
    let square = root.clone() * root;
    let interval: Interval<Decimal> = square.enclose(12)?;
    let (lower, upper) = interval.as_bounds();
    assert!(interval.contains(Decimal::from(2)));
    assert!(upper - lower <= Decimal::new(1, 12));
    Ok(())
}

#[cfg(all(feature = "json", any(feature = "apd", feature = "real")))]
#[test]
fn json_numbers_preserve_the_original_digits() -> Test {
    use numbers::{Decimal, json_number::JsonNumber};

    // These spellings distinguish exact input from a binary float or
    // an encoder which discards quantum and zero sign.
    for text in ["9007199254740993.00", "0.10000000000000000001", "-0.000"] {
        let number: JsonNumber<Decimal> = json::from_slice(text.as_bytes())?;
        assert_eq!(number.0.to_string(), text);
        assert_eq!(json::to_string(&number)?, text);
        assert_eq!(json::to_string(&number.0)?, format!(r#""{text}""#));
    }
    assert!(json::to_string(&JsonNumber(Bid64::INFINITY)).is_err());
    Ok(())
}

#[cfg(feature = "json")]
#[test]
fn json_cents_require_an_exact_fit() -> Test {
    use numbers::json_number::JsonNumber;

    type Cents = JsonNumber<Fixed64<2>>;
    for bytes in [b"123.45".as_slice(), br#""123.45""#] {
        let cents: Cents = json::from_slice(bytes)?;
        assert_eq!(cents.0, AMOUNT);
        assert_eq!(json::to_string(&cents)?, "123.45");
    }
    for bytes in [b"123.451".as_slice(), br#""123.451""#, b"1e100"] {
        assert!(json::from_slice::<Cents>(bytes).is_err());
    }
    Ok(())
}

#[cfg(all(feature = "json", any(feature = "apd", feature = "real")))]
#[test]
fn json_buffering_can_hide_a_loss_of_precision() -> Test {
    use numbers::{
        Decimal,
        json_number::{self, JsonNumber},
    };
    use serde::{Deserialize, de::value::F64Deserializer};

    // The locked serde_json can supply a Value as newly formatted text.
    // Only the direct input gives the adapter the original token.
    let text = "0.10000000000000000001";
    let direct: JsonNumber<Decimal> = json::from_str(text)?;
    assert_eq!(direct.0.to_string(), text);
    let value: json::Value = json::from_str(text)?;
    let buffered: JsonNumber<Decimal> = json::from_value(value)?;
    assert_eq!(buffered.0.to_string(), "0.1");

    // Receiving an f64 directly is distinguishable from receiving text.
    let float = || F64Deserializer::<json::Error>::new(0.1);
    assert!(JsonNumber::<Decimal>::deserialize(float()).is_err());
    let rounded: Decimal = json_number::shortest::deserialize(float())?;
    assert_eq!(rounded.to_string(), "0.1");
    Ok(())
}
