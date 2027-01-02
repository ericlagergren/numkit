//! Component exchange across the two num-bigint versions.
#![cfg(feature = "bigdecimal")]

use bigdecimal::{BigDecimal, num_bigint::BigInt};
use numkit::{Context, ConversionError, Decimal, MAX_EXPONENT};
use numkit_migrate::{from_bigdecimal, to_bigdecimal};

type Test = Result<(), Box<dyn std::error::Error>>;
const LIMIT: i64 = MAX_EXPONENT + Context::MAX_PRECISION as i64;

#[test]
fn coefficient_and_scale() -> Test {
    let wide: BigInt = "9876543210"
        .repeat(500)
        .parse()
        .map_err(|_| "invalid test coefficient")?;
    for coefficient in [BigInt::from(0), BigInt::from(-1200), wide.clone(), -wide] {
        for scale in [-LIMIT, -37, 0, 4, 251, LIMIT] {
            let input = BigDecimal::new(coefficient.clone(), scale);
            let value = from_bigdecimal(&input)?;
            assert_eq!(value.exponent(), -scale);
            assert_eq!(value.is_sign_negative(), coefficient < BigInt::from(0));
            assert_eq!(
                value.coefficient().to_bytes_le(),
                coefficient.to_bytes_le().1
            );
            let output = to_bigdecimal(&value)?;
            assert_eq!(output.as_bigint_and_scale(), input.as_bigint_and_scale());
        }
    }
    Ok(())
}

#[test]
fn decimal_cohorts() -> Test {
    for text in ["0", "0.000", "-1.20", "1234E+9", "1e-9999999"] {
        let value: Decimal = text.parse()?;
        assert!(
            from_bigdecimal(&to_bigdecimal(&value)?)?
                .total_cmp(&value)
                .is_eq()
        );
    }
    Ok(())
}

#[test]
fn rejection_preserves_the_input() -> Test {
    for scale in [i64::MIN, -LIMIT - 1, LIMIT + 1, i64::MAX] {
        for n in [0, -1] {
            let input = BigDecimal::new(BigInt::from(n), scale);
            assert_eq!(from_bigdecimal(&input), Err(ConversionError::Range));
            assert_eq!(input.fractional_digit_count(), scale);
        }
    }
    let zero = "-0.00".parse::<Decimal>()?;
    assert_eq!(to_bigdecimal(&zero), Err(ConversionError::Inexact));
    for text in ["NaN123", "-sNaN7", "Infinity", "-Infinity"] {
        let value: Decimal = text.parse()?;
        assert_eq!(to_bigdecimal(&value), Err(ConversionError::NonFinite));
    }
    Ok(())
}
