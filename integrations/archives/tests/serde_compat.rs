//! Exchange historical Serde byte strings through the real archive readers.

#[path = "../../../crates/numkit/tests/support/serde_cases.rs"]
mod cases;

use numkit::{Bid32, Complex};
use numkit_archives::{Num, Number};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn fixture(name: &str) -> Test<Vec<u8>> {
    let (_, hex) = cases::fields(name)?;
    assert!(hex.is_ascii() && hex.len().is_multiple_of(2), "{name}");
    Ok((0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16))
        .collect::<Result<_, _>>()?)
}

// Postcard, Borsh and rkyv frame byte strings differently. Supply the
// original payload via each archive's ordinary byte-vector serializer.
fn field<'a, T: Number>(name: &str, bytes: &'a [u8], valid: bool) -> Test<&'a [u8]> {
    let (payload, tail) = postcard::take_from_bytes::<&[u8]>(bytes)?;
    let frame = &bytes[..bytes.len() - tail.len()];
    let number = Num::<T>::from_bytes(payload);
    assert_eq!(number.is_ok(), valid, "{name}");
    if let Ok(value) = number {
        assert_eq!(postcard::to_allocvec(&value.0)?, frame, "{name}");
    }
    #[cfg(feature = "borsh")]
    {
        let bytes = borsh::to_vec(payload)?;
        let decoded = borsh::from_slice::<Num<T>>(&bytes);
        assert_eq!(decoded.is_ok(), valid, "{name}");
        if let Ok(value) = decoded {
            assert_eq!(borsh::to_vec(&value)?, bytes, "{name}");
            assert_eq!(postcard::to_allocvec(&value.0)?, frame, "{name}");
        }
    }
    #[cfg(feature = "rkyv")]
    {
        use rkyv::{Archived, access, deserialize, rancor::Error, to_bytes};

        let bytes = to_bytes::<Error>(&payload.to_vec())?;
        let raw = access::<Archived<Num<T>>, Error>(&bytes)?;
        assert_eq!(raw.as_slice(), payload, "{name}");
        let decoded = deserialize::<Num<T>, Error>(raw);
        assert_eq!(decoded.is_ok(), valid, "{name}");
        if let Ok(value) = decoded {
            assert_eq!(&to_bytes::<Error>(&value)?[..], &bytes[..], "{name}");
            assert_eq!(postcard::to_allocvec(&value.0)?, frame, "{name}");
        }
    }
    Ok(tail)
}

fn scalar<T: Number>(name: &str, valid: bool) -> Test {
    let bytes = fixture(name)?;
    assert!(field::<T>(name, &bytes, valid)?.is_empty(), "{name}");
    Ok(())
}

#[test]
fn historical_scalar_payloads() -> Test {
    cases::scalar_cases!(scalar);
    Ok(())
}

#[test]
fn complex_components_are_separate_fields() -> Test {
    let bytes = fixture("complex")?;
    let rest = field::<Bid32>("real", &bytes, true)?;
    assert!(field::<Bid32>("imaginary", rest, true)?.is_empty());
    let pair: Complex<Bid32> = postcard::from_bytes(&bytes)?;
    assert_eq!(pair.to_string(), "(1, -0)");
    assert_eq!(postcard::to_allocvec(&pair)?, bytes);
    Ok(())
}
