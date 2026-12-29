//! Native parameters, query results and appends against an in-memory engine.
#![allow(clippy::panic, reason = "a failure here should fail the test")]

#[path = "../../../crates/numkit/tests/support/database_cases.rs"]
mod golden;

use duckdb::{
    Connection, ToSql, params,
    types::{Decimal as Native, FromSql, ToSqlOutput, Value, ValueRef},
};
use numkit::{ConversionError, Decimal, Fixed64, Fixed128, Numeric, Rounding, Status};
use numkit_duckdb::DuckDecimal;

type Money = DuckDecimal<5, 2>;
type Test = Result<(), Box<dyn std::error::Error>>;
const LIMIT: i128 = 10_i128.pow(38);

#[test]
fn exact_conversion() -> Test {
    let x = Money::new(&Fixed64::<3>::from_raw(-12340))?;
    assert_eq!(x.to_string(), "-12.34");
    assert_eq!(x.to_decimal().scale(), 2);
    assert_eq!(x.into_fixed(), Fixed128::<2>::from_raw(-1234));
    assert_eq!(Money::new(&-Decimal::ZERO)?.to_string(), "0.00");
    assert_eq!(
        Money::new(&Numeric::<5, 1>::from_i128(123)?)?.to_string(),
        "12.30"
    );
    let long: Decimal = format!("1.23{}", "0".repeat(60)).parse()?;
    assert_eq!(Money::new(&long)?.to_string(), "1.23");
    assert_eq!(
        Money::new(&Decimal::new(1, 999999)),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Money::new(&Decimal::new(1, -999999)),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Money::new(&Decimal::from(1000)),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Money::new(&Decimal::new(1234, 3)),
        Err(ConversionError::Inexact)
    );
    for value in [Decimal::NAN, Decimal::INFINITY, -Decimal::INFINITY] {
        assert_eq!(Money::new(&value), Err(ConversionError::NonFinite));
        assert_eq!(
            Money::round_from(&value, Rounding::Down),
            Err(ConversionError::NonFinite)
        );
    }
    Ok(())
}

#[test]
fn explicit_rounding_and_carry() -> Test {
    let lost = Status::INEXACT | Status::ROUNDED;
    for (mode, pos, neg) in [
        (Rounding::HalfEven, 124, -124),
        (Rounding::HalfUp, 125, -125),
        (Rounding::HalfDown, 124, -124),
        (Rounding::HalfCeiling, 125, -124),
        (Rounding::HalfFloor, 124, -125),
        (Rounding::Ceiling, 125, -124),
        (Rounding::Floor, 124, -125),
        (Rounding::Down, 124, -124),
        (Rounding::Up, 125, -125),
        (Rounding::ZeroFiveUp, 124, -124),
    ] {
        for (raw, expected) in [(1245, pos), (-1245, neg)] {
            let (x, status) = Money::round_from(&Decimal::new(raw, 3), mode)?;
            assert_eq!(x.into_native().value(), expected);
            assert_eq!(status, lost);
        }
    }
    let (x, status) = Money::round_from(&Decimal::new(1251, 3), Rounding::ZeroFiveUp)?;
    assert_eq!(x.to_string(), "1.26");
    assert_eq!(status, lost);
    let (x, status) = Money::round_from(&Decimal::new(999995, 3), Rounding::Down)?;
    assert_eq!(x.to_string(), "999.99");
    assert_eq!(status, lost);
    assert_eq!(
        Money::round_from(&Decimal::new(999995, 3), Rounding::HalfEven),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Money::round_from(&Decimal::new(1230, 3), Rounding::Up)?.1,
        Status::ROUNDED
    );
    assert_eq!(
        Money::round_from(&Decimal::new(1, 1), Rounding::Up)?.1,
        Status::EMPTY
    );
    Ok(())
}

#[test]
fn reject_wrong_metadata_and_column_types() -> Test {
    let zero = Decimal::ZERO;
    assert!(DuckDecimal::<0, 0>::new(&zero).is_err());
    assert!(DuckDecimal::<39, 0>::new(&zero).is_err());
    assert!(DuckDecimal::<5, -1>::new(&zero).is_err());
    assert!(DuckDecimal::<5, 6>::new(&zero).is_err());
    assert!(DuckDecimal::<257, 0>::round_from(&zero, Rounding::Down).is_err());
    for raw in [LIMIT, -LIMIT, i128::MIN, i128::MAX] {
        assert_eq!(
            DuckDecimal::<38, 0>::new(&Decimal::new(raw, 0)),
            Err(ConversionError::Range)
        );
    }
    for field in [
        ValueRef::Null,
        ValueRef::Text(b"1.23"),
        ValueRef::Double(1.23),
        ValueRef::HugeInt(1),
        ValueRef::Decimal(Native::new(6, 2, 123)?),
        ValueRef::Decimal(Native::new(5, 3, 1230)?),
    ] {
        assert!(Money::column_result(field).is_err());
    }
    let db = Connection::open_in_memory()?;
    for sql in [
        "SELECT 123::HUGEINT",
        "SELECT 1.23::DECIMAL(6,2)",
        "SELECT 1.230::DECIMAL(5,3)",
    ] {
        assert!(db.query_row(sql, [], |row| row.get::<_, Money>(0)).is_err());
    }
    Ok(())
}

fn parameter<const W: i16, const S: i16>(db: &Connection, n: i128) -> Test {
    let amount = DuckDecimal::<W, S>::new(&Fixed128::<S>::from_raw(n))?;
    let ToSqlOutput::Owned(Value::Decimal(bound)) = amount.to_sql()? else {
        panic!("expected a DECIMAL parameter")
    };
    assert_eq!(i16::from(bound.width()), W);
    assert_eq!(i16::from(bound.scale()), S);
    assert_eq!(bound.value(), n);
    let (ty, text): (String, String) = db.query_row(
        "SELECT typeof(?), CAST(? AS VARCHAR)",
        params![amount, amount],
        |row| Ok((row.get(0)?, row.get(1)?)),
    )?;
    assert_eq!(ty, format!("DECIMAL({W},{S})"));
    // DuckDB omits the leading zero for DECIMAL(W,W), e.g. "-.9".
    // Check numeric identity and the retained exponent separately.
    let returned = text.parse::<Decimal>()?;
    assert_eq!(returned, amount.to_decimal());
    assert_eq!(returned.scale(), i64::from(S));
    Ok(())
}

#[test]
fn native_bind_preserves_declared_width_and_scale() -> Test {
    let db = Connection::open_in_memory()?;
    for sign in [-1, 0, 1] {
        parameter::<1, 1>(&db, sign * 9)?;
        parameter::<4, 2>(&db, sign * 9999)?;
        parameter::<5, 2>(&db, sign * 99999)?;
        parameter::<9, 0>(&db, sign * 999999999)?;
        parameter::<10, 3>(&db, sign * (10_i128.pow(10) - 1))?;
        parameter::<18, 0>(&db, sign * (10_i128.pow(18) - 1))?;
        parameter::<19, 8>(&db, sign * (10_i128.pow(19) - 1))?;
        parameter::<38, 0>(&db, sign * (LIMIT - 1))?;
        parameter::<38, 38>(&db, sign * (LIMIT - 1))?;
        parameter::<38, 38>(&db, sign)?;
    }
    Ok(())
}

#[test]
fn nullable_columns_through_parameters_and_appender() -> Test {
    type Whole = DuckDecimal<38, 0>;
    type Fraction = DuckDecimal<38, 38>;
    let db = Connection::open_in_memory()?;
    db.execute_batch("CREATE TABLE amounts (id INTEGER, x DECIMAL(38,0), y DECIMAL(38,38))")?;
    let mut amounts = Vec::new();
    for (index, n) in [
        None,
        Some(1),
        Some(-1),
        Some(LIMIT - 1),
        Some(1 - LIMIT),
        Some(0),
    ]
    .into_iter()
    .enumerate()
    {
        let x = n.map(|n| Whole::new(&Decimal::new(n, 0))).transpose()?;
        let y = n.map(|n| Fraction::new(&Decimal::new(n, 38))).transpose()?;
        db.execute(
            "INSERT INTO amounts VALUES (?, ?, ?)",
            params![index as i32, x, y],
        )?;
        amounts.push((x, y));
    }
    let mut appender = db.appender("amounts")?;
    for (index, (x, y)) in amounts.iter().copied().enumerate() {
        appender.append_row(params![(index + amounts.len()) as i32, x, y])?;
    }
    appender.flush()?;
    let actual = db
        .prepare("SELECT x, y FROM amounts ORDER BY id")?
        .query_map([], |row| {
            Ok((
                row.get::<_, Option<Whole>>(0)?,
                row.get::<_, Option<Fraction>>(1)?,
            ))
        })?
        .collect::<duckdb::Result<Vec<_>>>()?;
    amounts.extend_from_within(..);
    assert_eq!(actual, amounts);
    Ok(())
}

#[test]
fn golden_decimal_columns() -> Test {
    type Amount = DuckDecimal<38, 2>;
    let db = Connection::open_in_memory()?;
    db.execute_batch("CREATE TABLE samples (bound DECIMAL(38,2), parsed DECIMAL(38,2))")?;
    let mut insert = db.prepare(
        "INSERT INTO samples VALUES (?, CAST(? AS DECIMAL(38,2))) RETURNING bound, parsed",
    )?;
    for &(input, text, expected) in golden::CASES {
        let result = Amount::new(&input.parse::<Decimal>()?);
        let coefficient = match expected {
            Err(error) => {
                // Reject before binding. A SQL cast can round discarded digits.
                assert_eq!(result, Err(error), "{input}");
                continue;
            }
            Ok(n) => n,
        };
        // Compare the native bind with the engine's own decimal text parser.
        let (bound, parsed): (Amount, Amount) =
            insert.query_row(params![result?, text], |r| Ok((r.get(0)?, r.get(1)?)))?;
        for amount in [bound, parsed] {
            let native = amount.into_native();
            assert_eq!((native.width(), native.scale()), (38, 2), "{input}");
            assert_eq!(native.value(), coefficient, "{input}");
            if coefficient == 0 {
                assert_eq!(amount.to_string(), "0.00", "{input}");
            }
        }
    }
    Ok(())
}
