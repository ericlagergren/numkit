#![doc = include_str!("../README.md")]

use js_sys::{Array, JsString, Number, Object, RangeError, SyntaxError, TypeError};
use numkit::{Bid128, ConversionError, Rounding, Status};
use wasm_bindgen::{JsCast, JsValue, prelude::wasm_bindgen};

#[wasm_bindgen(typescript_custom_section)]
const TYPES: &str = r#"
export type Rounding128 =
    | "halfEven" | "halfUp" | "halfDown" | "halfCeiling" | "halfFloor"
    | "down" | "up" | "ceiling" | "floor" | "zeroFiveUp";
export interface Result128 {
    value: string;
    flags: string[];
}
"#;

// Avoid string coercion, including TextEncoder's implicit conversion of
// Number to already-rounded text. Check the JS length before copying.
fn text(input: &JsValue) -> Result<String, JsValue> {
    let s = input
        .dyn_ref::<JsString>()
        .ok_or_else(|| TypeError::new("expected a primitive string"))?;
    if s.length() > 65_536 {
        return Err(RangeError::new("string exceeds 65536 UTF-16 code units").into());
    }
    s.as_string()
        .ok_or_else(|| TypeError::new("expected a primitive string").into())
}

fn operand(input: &JsValue) -> Result<Bid128, JsValue> {
    Bid128::parse_quantum(&text(input)?).map_err(|error| match error {
        ConversionError::Invalid => SyntaxError::new("invalid decimal128 literal").into(),
        _ => RangeError::new(&error.to_string()).into(),
    })
}

fn mode(input: &JsValue) -> Result<Rounding, JsValue> {
    match text(input)?.as_str() {
        "halfEven" => Ok(Rounding::HalfEven),
        "halfUp" => Ok(Rounding::HalfUp),
        "halfDown" => Ok(Rounding::HalfDown),
        "halfCeiling" => Ok(Rounding::HalfCeiling),
        "halfFloor" => Ok(Rounding::HalfFloor),
        "down" => Ok(Rounding::Down),
        "up" => Ok(Rounding::Up),
        "ceiling" => Ok(Rounding::Ceiling),
        "floor" => Ok(Rounding::Floor),
        "zeroFiveUp" => Ok(Rounding::ZeroFiveUp),
        _ => Err(RangeError::new("unknown decimal128 rounding mode").into()),
    }
}

const CONDITIONS: &[(Status, &str)] = &[
    (Status::CLAMPED, "CLAMPED"),
    (Status::CONVERSION_SYNTAX, "CONVERSION_SYNTAX"),
    (Status::DIVISION_BY_ZERO, "DIVISION_BY_ZERO"),
    (Status::DIVISION_IMPOSSIBLE, "DIVISION_IMPOSSIBLE"),
    (Status::DIVISION_UNDEFINED, "DIVISION_UNDEFINED"),
    (Status::INEXACT, "INEXACT"),
    (Status::INVALID_OPERATION, "INVALID_OPERATION"),
    (Status::OVERFLOW, "OVERFLOW"),
    (Status::ROUNDED, "ROUNDED"),
    (Status::SUBNORMAL, "SUBNORMAL"),
    (Status::UNDERFLOW, "UNDERFLOW"),
    (Status::INSUFFICIENT_STORAGE, "INSUFFICIENT_STORAGE"),
    (Status::INVALID_CONTEXT, "INVALID_CONTEXT"),
    (Status::LOST_DIGITS, "LOST_DIGITS"),
];

// Return a plain JS object. No Rust handles need to be kept alive or freed.
fn report((value, status): (Bid128, Status)) -> Result<Object, JsValue> {
    let flags = Array::new();
    for &(condition, name) in CONDITIONS {
        if status.contains(condition) {
            flags.push(&JsValue::from_str(name));
        }
    }
    let value = Array::of2(&"value".into(), &value.to_string().into());
    let flags = Array::of2(&"flags".into(), &flags);
    Object::from_entries(&Array::of2(&value, &flags))
}

/// Parse decimal128 text preserving the value, sign and quantum. Throw if
/// any digit must be dropped or the exponent must be clamped.
#[wasm_bindgen]
pub fn exact128(
    #[wasm_bindgen(unchecked_param_type = "string")] input: &JsValue,
) -> Result<String, JsValue> {
    Ok(operand(input)?.to_string())
}

/// Parse decimal text with one explicit rounding step, returning all flags.
#[wasm_bindgen(unchecked_return_type = "Result128")]
pub fn round128(
    #[wasm_bindgen(unchecked_param_type = "string")] input: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "Rounding128")] rounding: &JsValue,
) -> Result<Object, JsValue> {
    let result = Bid128::parse_round(&text(input)?, mode(rounding)?)
        .map_err(|_| SyntaxError::new("invalid decimal128 literal"))?;
    report(result)
}

macro_rules! binary {
    ($name:ident, $method:ident, $doc:literal) => {
        #[doc = $doc]
        #[wasm_bindgen(unchecked_return_type = "Result128")]
        pub fn $name(
            #[wasm_bindgen(unchecked_param_type = "string")] left: &JsValue,
            #[wasm_bindgen(unchecked_param_type = "string")] right: &JsValue,
            #[wasm_bindgen(unchecked_param_type = "Rounding128")] rounding: &JsValue,
        ) -> Result<Object, JsValue> {
            report(operand(left)?.$method(operand(right)?, mode(rounding)?))
        }
    };
}

binary!(add128, add_round, "Add two exact decimal128 operands.");
binary!(sub128, sub_round, "Subtract right from left.");
binary!(mul128, mul_round, "Multiply two exact decimal128 operands.");
binary!(
    div128,
    div_round,
    "Divide left by right, reporting exceptional results as flags."
);

/// Multiply a and b and add c with a single rounding.
#[wasm_bindgen(unchecked_return_type = "Result128")]
pub fn fma128(
    #[wasm_bindgen(unchecked_param_type = "string")] a: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "string")] b: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "string")] c: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "Rounding128")] rounding: &JsValue,
) -> Result<Object, JsValue> {
    report(operand(a)?.mul_add_round(operand(b)?, operand(c)?, mode(rounding)?))
}

/// Round to an integer number of fractional places. A negative scale rounds
/// to tens, hundreds and so on. Scale must be a safe JavaScript integer.
#[wasm_bindgen(unchecked_return_type = "Result128")]
pub fn quantize128(
    #[wasm_bindgen(unchecked_param_type = "string")] input: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "number")] scale: &JsValue,
    #[wasm_bindgen(unchecked_param_type = "Rounding128")] rounding: &JsValue,
) -> Result<Object, JsValue> {
    let value = operand(input)?;
    let places = scale
        .as_f64()
        .ok_or_else(|| TypeError::new("expected a numeric scale"))?;
    if !Number::is_safe_integer(scale) {
        return Err(RangeError::new("scale must be a safe integer").into());
    }
    report(value.quantize_round(places as i64, mode(rounding)?))
}

#[cfg(test)]
mod tests {
    use super::{Bid128, CONDITIONS, Status};

    #[test]
    fn every_condition_has_one_label() {
        let mut seen = Status::EMPTY;
        let mut names = std::collections::BTreeSet::new();
        for &(flag, name) in CONDITIONS {
            assert!(!flag.is_empty());
            assert!(!seen.intersects(flag));
            assert!(names.insert(name));
            seen |= flag;
        }
        assert_eq!(seen, Status::ALL);
    }

    #[test]
    fn display_round_trips_canonical_bits() {
        for exponent in [-6176, -6143, -7, -6, -1, 0, 1, 6111] {
            for n in ["0", "1", "1200", "9999999999999999999999999999999999"] {
                for sign in ["", "-"] {
                    let s = format!("{sign}{n}E{exponent}");
                    let x = Bid128::parse_quantum(&s).unwrap();
                    let roundtrip = Bid128::parse_quantum(&x.to_string()).unwrap();
                    assert_eq!(x.to_bits(), roundtrip.to_bits(), "{s}");
                }
            }
        }
    }
}
