//! Run with NUMKIT_BSON_CORPUS naming a directory that holds
//! decimal128-1.json through decimal128-7.json from the MongoDB
//! specifications. Their license differs from this repository's.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(feature = "serde")]

use std::{env, fs, path::Path};

use bson::{deserialize_from_slice, serialize_to_vec};
use numkit::Bid128;
use numkit_bson::BsonDecimal;
use serde::{Deserialize, Serialize};
use serde_json::Value;

#[derive(Deserialize, Serialize)]
struct Single {
    d: BsonDecimal,
}

fn hex(text: &str) -> Vec<u8> {
    text.as_bytes()
        .chunks(2)
        .map(|x| u8::from_str_radix(std::str::from_utf8(x).unwrap(), 16).unwrap())
        .collect()
}

/// Extended JSON text for the field d.
fn number(case: &Value, key: &str) -> Option<String> {
    let json: Value = serde_json::from_str(case.get(key)?.as_str().unwrap()).unwrap();
    Some(json["d"]["$numberDecimal"].as_str().unwrap().to_owned())
}

#[test]
#[ignore = "needs NUMKIT_BSON_CORPUS"]
fn match_the_mongodb_corpus() {
    let dir = env::var_os("NUMKIT_BSON_CORPUS").expect("set NUMKIT_BSON_CORPUS");
    let (mut valid, mut errors) = (0, 0);
    for i in 1..=7 {
        let path = Path::new(&dir).join(format!("decimal128-{i}.json"));
        let suite: Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
        for case in suite["valid"].as_array().into_iter().flatten() {
            let bytes = hex(case["canonical_bson"].as_str().unwrap());
            let value: Single = deserialize_from_slice(&bytes).unwrap();
            assert_eq!(serialize_to_vec(&value).unwrap(), bytes, "{case}");
            valid += 1;
            // Marked cases lose the NaN sign or diagnostic in JSON.
            if case["lossy"] == true {
                continue;
            }
            let text = number(case, "canonical_extjson").unwrap();
            assert_eq!(value.d.0.to_string(), text, "{case}");
            for text in [Some(text), number(case, "degenerate_extjson")] {
                let Some(text) = text else { continue };
                let parsed = Bid128::parse_exact(&text).unwrap();
                assert_eq!(parsed.to_bits(), value.d.0.to_bits(), "{case}");
            }
        }
        for case in suite["parseErrors"].as_array().into_iter().flatten() {
            let text = case["string"].as_str().unwrap();
            assert!(Bid128::parse_exact(text).is_err(), "{case}");
            errors += 1;
        }
    }
    assert_eq!((valid, errors), (605, 131));
}
