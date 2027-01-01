//! Tuple layouts and validation for composite numeric types.
#![cfg(feature = "serde")]

use numkit::{Ball, Bid32, Complex, Dpd64, Dual, Fixed64, Interval};
use serde::{Serialize, de::DeserializeOwned};

type Test = Result<(), Box<dyn std::error::Error>>;

fn round_trip<T>(x: &T, json: &str) -> Test
where
    T: Serialize + DeserializeOwned + core::fmt::Debug + PartialEq,
{
    assert_eq!(serde_json::to_string(x)?, json);
    assert_eq!(&serde_json::from_str::<T>(json)?, x);
    let bytes = postcard::to_allocvec(x)?;
    assert_eq!(&postcard::from_bytes::<T>(&bytes)?, x);
    Ok(())
}

#[test]
fn tuples() -> Test {
    let a = Bid32::from_bits(0x3280_0001);
    let b = -Bid32::ZERO;
    let pair = Complex::new(a, b);
    round_trip(&pair, r#"["1","-0"]"#)?;
    let bytes = postcard::to_allocvec(&pair)?;
    assert_eq!(bytes, [4, 0x32, 0x80, 0, 1, 4, 0xb2, 0x80, 0, 0]);
    let z: Complex<Bid32> = postcard::from_bytes(&bytes)?;
    assert_eq!(z.im.to_bits(), b.to_bits());
    round_trip(&Dual::new(b, a), r#"["-0","1"]"#)?;
    round_trip(&Ball::new(a, b)?, r#"["1","-0"]"#)?;
    round_trip(&Interval::new(b, a)?, r#"["-0","1"]"#)?;
    let x = Fixed64::<2>::from_raw(123);
    round_trip(&Interval::singleton(x)?, r#"["1.23","1.23"]"#)?;
    Ok(())
}

#[test]
fn reject_invalid_enclosures() -> Test {
    for text in [
        r#"["2","1"]"#,
        r#"["0","Infinity"]"#,
        r#"["NaN","1"]"#,
        r#"["1"]"#,
        r#"["1","2","3"]"#,
    ] {
        assert!(serde_json::from_str::<Interval<Bid32>>(text).is_err());
    }
    for text in [r#"["1","-1"]"#, r#"["0","Infinity"]"#, r#"["NaN","0"]"#] {
        assert!(serde_json::from_str::<Ball<Bid32>>(text).is_err());
    }
    for pair in [
        (Bid32::ONE, -Bid32::ONE),
        (Bid32::NAN, Bid32::ZERO),
        (Bid32::ZERO, Bid32::INFINITY),
    ] {
        let raw = postcard::to_allocvec(&pair)?;
        assert!(postcard::from_bytes::<Interval<Bid32>>(&raw).is_err());
        assert!(postcard::from_bytes::<Ball<Bid32>>(&raw).is_err());
    }
    Ok(())
}

#[test]
fn preserve_special_components() -> Test {
    let x = Dpd64::from_bits(Dpd64::ZERO.to_bits() | 0x3ff);
    let nan = "-sNaN456".parse::<Dpd64>()?;
    let z = Dual::new(x, nan);
    let raw = postcard::to_allocvec(&z)?;
    let copy: Dual<Dpd64> = postcard::from_bytes(&raw)?;
    assert_eq!(copy.value.to_bits(), x.to_bits());
    assert_eq!(copy.derivative.to_bits(), nan.to_bits());
    assert_eq!(serde_json::to_string(&z)?, r#"["999","-sNaN456"]"#);
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn arbitrary_precision_and_surd_invariants() -> Test {
    use numkit::{Decimal, QuadraticSurd, Rational};
    let x = "-0.000".parse::<Decimal>()?;
    let y = "3.2500".parse::<Decimal>()?;
    round_trip(
        &Interval::new(x.clone(), y.clone())?,
        r#"["-0.000","3.2500"]"#,
    )?;
    round_trip(&Ball::new(x, y)?, r#"["-0.000","3.2500"]"#)?;
    let a: Rational = "1/2".parse()?;
    let z = QuadraticSurd::new(a.clone(), -Rational::ONE, "2/3".parse()?)?;
    round_trip(&z, r#"["1/2","2/3",true]"#)?;
    for (x, sign) in [(&z, 1), (&z.clone().conjugate(), 0)] {
        let bytes = [3, 1, 1, 2, 3, 1, 2, 3, sign];
        assert_eq!(postcard::to_allocvec(x)?, bytes);
        assert_eq!(&postcard::from_bytes::<QuadraticSurd>(&bytes)?, x);
    }
    round_trip(&QuadraticSurd::from(a.clone()), r#"["1/2","0",false]"#)?;
    for (q, sign) in [("-1", false), ("0", true), ("4/9", false)] {
        let malformed = (&a, q.parse::<Rational>()?, sign);
        assert!(serde_json::from_slice::<QuadraticSurd>(&serde_json::to_vec(&malformed)?).is_err());
        assert!(
            postcard::from_bytes::<QuadraticSurd>(&postcard::to_allocvec(&malformed)?).is_err()
        );
    }
    Ok(())
}
