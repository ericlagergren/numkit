//! Independent Postcard and CBOR rational wire vectors.
//! Regenerate with `node tools/rational_wire.mjs`.
#![cfg(test)]
#![cfg(feature = "serde")]

use numkit::{Rational32, Rational64, Rational128, Rational256};
use serde::{Serialize, de::DeserializeOwned};

fn hex(s: &str) -> Vec<u8> {
    assert!(s.len().is_multiple_of(2));
    s.as_bytes()
        .as_chunks::<2>()
        .0
        .iter()
        .map(|b| u8::from_str_radix(std::str::from_utf8(b).unwrap(), 16).unwrap())
        .collect()
}

fn check<T: Serialize + DeserializeOwned + ToString>(bits: usize) {
    let mut count = 0;
    for row in include_str!("rational_wire.txt").lines() {
        let fields: Vec<_> = row.split_ascii_whitespace().collect();
        let [needed, text, length, header, body]: [&str; 5] = fields.try_into().unwrap();
        let needed: usize = needed.parse().unwrap();
        let body = hex(body);
        let mut pc = hex(length);
        let mut cb = hex(header);
        pc.extend_from_slice(&body);
        cb.extend_from_slice(&body);

        let a = postcard::from_bytes::<T>(&pc);
        let b = ciborium::from_reader::<T, _>(cb.as_slice());
        count += 1;
        // Width zero denotes malformed input in a valid outer byte string.
        if needed == 0 || needed > bits {
            assert!(a.is_err(), "Postcard accepted row {count} at {bits} bits");
            assert!(b.is_err(), "CBOR accepted row {count} at {bits} bits");
            continue;
        }

        let (a, b) = (a.unwrap(), b.unwrap());
        assert_eq!(a.to_string(), text, "Postcard row {count}");
        assert_eq!(b.to_string(), text, "CBOR row {count}");
        let mut out = Vec::new();
        ciborium::into_writer(&a, &mut out).unwrap();
        assert_eq!(out, cb, "Postcard to CBOR row {count}");
        let out = postcard::to_allocvec(&b).unwrap();
        assert_eq!(out, pc, "CBOR to Postcard row {count}");
    }
    assert_eq!(count, 32);
}

#[test]
fn canonical_bodies_and_component_limits() {
    check::<Rational32>(32);
    check::<Rational64>(64);
    check::<Rational128>(128);
    check::<Rational256>(256);
    #[cfg(feature = "alloc")]
    check::<numkit::Rational>(usize::MAX);
}
