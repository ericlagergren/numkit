//! Validate actual numkit JSON with an independent JSON Schema engine.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

#[path = "../../../crates/numkit/tests/support/serde_cases.rs"]
mod cases;

use jsonschema::Validator;
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Decimal, DotNetDecimal, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rational, Rational32,
    Rational64, Rational128, Rational256, Scaled96, Scaled128, Scaled256,
};
use numkit_schemars::Num;
use schemars::{JsonSchema, generate::SchemaSettings, schema_for};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use serde_json::{Value, json};

type Test = Result<(), Box<dyn std::error::Error>>;

fn output<T: JsonSchema>() -> Value {
    json!(
        SchemaSettings::draft2020_12()
            .for_serialize()
            .into_generator()
            .into_root_schema_for::<T>()
    )
}

fn validators<T: JsonSchema>() -> (Validator, Validator) {
    let input = json!(schema_for!(T));
    let output = output::<T>();
    (
        jsonschema::validator_for(&input).unwrap(),
        jsonschema::validator_for(&output).unwrap(),
    )
}

fn check<T: Serialize + DeserializeOwned>(values: &[T]) -> Test
where
    Num<T>: JsonSchema,
{
    let (input, output) = validators::<Num<T>>();
    for value in values {
        let raw = serde_json::to_value(value)?;
        assert!(raw.is_string());
        assert_eq!(raw, serde_json::to_value(Num(value))?);
        assert!(input.is_valid(&raw), "{raw}");
        assert!(output.is_valid(&raw), "{raw}");
        let decoded: Num<T> = serde_json::from_value(raw.clone())?;
        assert_eq!(raw, serde_json::to_value(decoded)?);
    }
    Ok(())
}

#[test]
fn fraction_strings_and_integers() -> Test {
    check(&[Rational32::new(i32::MIN, u32::MAX)?, Rational32::ZERO])?;
    check(&[Rational64::new(i64::MIN, u64::MAX)?])?;
    check(&[Rational128::new(i128::MIN, u128::MAX)?])?;
    check(&[Rational256::new(Fixed256::MIN, [u64::MAX; 4])?])?;
    check(&[
        Rational::ONE,
        Rational::new(-2, 3)?,
        format!("1{}/17", "0".repeat(100)).parse()?,
    ])?;
    let (input, output) = validators::<Num<Rational>>();
    for spelling in ["+01/002", "-2/1", "0/3", "-0"] {
        let value = json!(spelling);
        assert!(input.is_valid(&value));
        assert!(!output.is_valid(&value));
        let canonical = serde_json::from_value::<Num<Rational>>(value)?;
        assert!(output.is_valid(&json!(canonical)));
    }
    for value in [
        json!(1),
        json!(1.5),
        json!("1/0"),
        json!("0/000"),
        json!("1/-2"),
        json!("2.0"),
        json!("1/"),
        json!("2/3/4"),
        json!(null),
    ] {
        assert!(!input.is_valid(&value));
        assert!(!output.is_valid(&value));
        assert!(serde_json::from_value::<Num<Rational>>(value).is_err());
    }
    Ok(())
}

#[test]
fn special_values_and_exponents() -> Test {
    macro_rules! ieee {
        ($($t:ty),+) => {$(
            check(&[<$t>::MIN, <$t>::MAX, <$t>::MIN_POSITIVE_SUBNORMAL, <$t>::NEG_INFINITY, <$t>::NAN,
                "-0.00".parse()?, "-sNaN123".parse()?])?;
        )+};
    }
    ieee!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    check(&[
        Decimal::INFINITY,
        "-NaN15".parse()?,
        "1.2300E+43".parse()?,
        "-0E-12".parse()?,
    ])?;
    let (input, output) = validators::<Num<Decimal>>();
    for text in ["+INF", "NAN007", ".5", "02.", "+5e-6"] {
        let value = json!(text);
        assert!(input.is_valid(&value));
        assert!(!output.is_valid(&value));
        let parsed: Num<Decimal> = serde_json::from_value(value)?;
        assert!(output.is_valid(&json!(parsed)));
    }
    for text in ["nonsense", "1.2.3", "1e", "+.", "sNaN-1", "1/2"] {
        assert!(!input.is_valid(&json!(text)));
        assert!(!output.is_valid(&json!(text)));
    }
    Ok(())
}

#[test]
fn finite_families() -> Test {
    check(&[Scaled96::new(-1, 127)?, Scaled96::new(1, -2)?])?;
    check(&[
        Scaled128::new(0, i32::MIN),
        Scaled128::new(i128::MAX, i32::MAX),
    ])?;
    check(&[Scaled256::MAX])?;
    check(&[DotNetDecimal::MAX, "-0.000".parse()?, "1e-28".parse()?])?;
    check(&[Compact64::MIN, Compact64::MAX])?;
    check(&[Fixed32::<0>::MAX, Fixed32::ZERO])?;
    check(&[Fixed64::<-3>::MIN, Fixed64::ZERO])?;
    check(&[Fixed96::<28>::MAX])?;
    check(&[Fixed128::<{ i16::MAX }>::MIN])?;
    check(&[Fixed256::<{ i16::MIN }>::MAX])?;
    check(&[Numeric::<7, 2>::MAX, Numeric::ZERO])?;
    let (input, output) = validators::<Num<Fixed64<2>>>();
    assert!(input.is_valid(&json!("12.3")));
    assert!(!output.is_valid(&json!("12.3")));
    for value in [json!(1), json!("NaN"), json!("-Infinity")] {
        assert!(!input.is_valid(&value));
        assert!(!output.is_valid(&value));
    }
    Ok(())
}

#[derive(Serialize, Deserialize, JsonSchema)]
struct Invoice {
    #[schemars(with = "Num<Fixed64<2>>")]
    price: Fixed64<2>,
    rate: Num<Fixed64<4>>,
    ratio: Option<Num<Rational>>,
    total: Num<Numeric<12, 2>>,
}

#[test]
fn schema_annotations_and_definitions() -> Test {
    let row = Invoice {
        price: Fixed64::from_raw(12345),
        rate: Num(Fixed64::from_raw(-50)),
        ratio: Some(Num(Rational::new(-2, 3)?)),
        total: Num("123.45".parse()?),
    };
    let schema = output::<Invoice>();
    let defs = &schema["$defs"];
    assert_eq!(defs["NumkitFixed64_2"]["x-numkit-scale"], 2);
    assert_eq!(defs["NumkitFixed64_4"]["x-numkit-scale"], 4);
    assert_eq!(defs["NumkitNumeric_12_2"]["x-numkit-precision"], 12);
    let validator = jsonschema::validator_for(&schema)?;
    let mut data = json!(row);
    assert_eq!(
        data,
        json!({"price":"123.45","rate":"-0.0050","ratio":"-2/3","total":"123.45"})
    );
    assert!(validator.is_valid(&data));
    data["ratio"] = Value::Null;
    assert!(validator.is_valid(&data));
    data["rate"] = json!("2.00");
    assert!(!validator.is_valid(&data));
    Ok(())
}

#[test]
fn historical_scalar_strings() -> Test {
    fn scalar<T: Serialize + DeserializeOwned>(name: &str, valid: bool) -> Test
    where
        Num<T>: JsonSchema,
    {
        let (text, _) = cases::fields(name)?;
        let json = serde_json::from_str(text)?;
        let (input, output) = validators::<Num<T>>();
        assert_eq!(input.is_valid(&json), valid, "{name}");
        assert_eq!(output.is_valid(&json), valid, "{name}");
        let decoded = serde_json::from_str::<Num<T>>(text);
        assert_eq!(decoded.is_ok(), valid, "{name}");
        if let Ok(value) = decoded {
            assert_eq!(serde_json::to_string(&value)?, text, "{name}");
        }
        Ok(())
    }
    cases::scalar_cases!(scalar);
    Ok(())
}

#[test]
fn complex_cartesian_text_preserves_quoted_components() -> Test {
    use numkit::Complex;

    // The schema is for a pair of quoted scalars. Cartesian notation is
    // a separate Display/FromStr contract, including the imaginary zero sign.
    let (text, _) = cases::fields("complex")?;
    let json = serde_json::from_str(text)?;
    let (input, output) = validators::<[Num<Bid32>; 2]>();
    assert!(input.is_valid(&json) && output.is_valid(&json));
    let pair: Complex<Bid32> = serde_json::from_str(text)?;
    let cartesian = pair.to_string();
    assert_eq!(cartesian, "(1, -0)");
    assert!(!input.is_valid(&json!(cartesian)));
    let restored: Complex<Bid32> = cartesian.parse()?;
    assert_eq!(serde_json::to_string(&restored)?, text);
    Ok(())
}
