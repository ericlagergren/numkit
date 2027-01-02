//! Exercise actual SQL planning, grouping, constant folding and execution.

use std::{
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};

use arrow_array::{
    Array, ArrayRef, Decimal32Array, Decimal64Array, Decimal128Array, Decimal256Array, Int64Array,
    RecordBatch,
    cast::AsArray,
    types::{Decimal32Type, Decimal64Type, Decimal256Type, Int64Type},
};
use arrow_schema::DataType;
use datafusion::prelude::SessionContext;
use datafusion_common::Result;
use numkit::{Rounding, Scaled256};
use numkit_datafusion::{divide_to, multiply_to, round_to};

fn session() -> Result<SessionContext> {
    let ctx = SessionContext::new();
    let prices = Decimal128Array::from(vec![
        Some(-1245),
        Some(1245),
        Some(1255),
        Some(1260),
        None,
        Some(1025),
    ])
    .with_precision_and_scale(10, 3)?;
    let units = Decimal32Array::from(vec![Some(10), Some(10), Some(20), Some(20), Some(0), None])
        .with_precision_and_scale(4, 1)?;
    ctx.register_batch(
        "items",
        RecordBatch::try_from_iter([
            ("price", Arc::new(prices) as ArrayRef),
            ("units", Arc::new(units) as ArrayRef),
        ])?,
    )?;
    let cents = DataType::Decimal64(8, 2);
    ctx.register_udf(round_to("cents", cents.clone(), Rounding::HalfEven)?);
    ctx.register_udf(multiply_to("line_cost", cents.clone(), Rounding::HalfEven)?);
    ctx.register_udf(divide_to("unit_price", cents, Rounding::HalfUp)?);
    Ok(ctx)
}

#[tokio::test]
async fn nullable_mixed_scales() -> Result<()> {
    let ctx = session()?;
    let df = ctx
        .sql("SELECT cents(price), unit_price(price, units), line_cost(price, units) FROM items")
        .await?;
    let ty = DataType::Decimal64(8, 2);
    for field in df.schema().fields() {
        assert_eq!(field.data_type(), &ty);
    }
    let batches = df.collect().await?;
    assert_eq!(batches.len(), 1);
    for (column, expected) in [
        [Some(-124), Some(124), Some(126), Some(126), None, Some(102)],
        [Some(-125), Some(125), Some(63), Some(63), None, None],
        [Some(-124), Some(124), Some(251), Some(252), None, None],
    ]
    .into_iter()
    .enumerate()
    {
        let a = batches[0].column(column);
        assert_eq!(a.data_type(), &ty);
        let a = a.as_any().downcast_ref::<Decimal64Array>().unwrap();
        assert_eq!(a.iter().collect::<Vec<_>>(), expected);
    }
    Ok(())
}

#[tokio::test]
async fn group_on_rounded_values() -> Result<()> {
    let ctx = session()?;
    let batches = ctx
        .sql(
            "SELECT cents(price) AS bucket, COUNT(*) AS n FROM items
         GROUP BY cents(price) ORDER BY bucket NULLS LAST",
        )
        .await?
        .collect()
        .await?;
    let mut rows = Vec::new();
    for batch in batches {
        let k = batch
            .column(0)
            .as_any()
            .downcast_ref::<Decimal64Array>()
            .unwrap();
        let n = batch
            .column(1)
            .as_any()
            .downcast_ref::<Int64Array>()
            .unwrap();
        rows.extend(k.iter().zip(n.values().iter().copied()));
    }
    assert_eq!(
        rows,
        [
            (Some(-124), 1),
            (Some(102), 1),
            (Some(124), 1),
            (Some(126), 2),
            (None, 1)
        ]
    );
    Ok(())
}

#[tokio::test]
async fn folded_literals_and_scalar_broadcast() -> Result<()> {
    let ctx = session()?;
    let batches = ctx
        .sql(
            "SELECT unit_price(price, CAST(2 AS DECIMAL(4, 0))),
         cents(CAST(1.245 AS DECIMAL(4, 3))), cents(NULL),
         line_cost(CAST(-2 AS DECIMAL(4, 0)), price),
         line_cost(units, NULL),
         line_cost(CAST(3 AS DECIMAL(4, 1)), CAST(7 AS DECIMAL(4, 2))) FROM items",
        )
        .await?
        .collect()
        .await?;
    let batch = &batches[0];
    assert_eq!(batch.num_rows(), 6);
    let q = batch
        .column(0)
        .as_any()
        .downcast_ref::<Decimal64Array>()
        .unwrap();
    assert_eq!(
        q.iter().collect::<Vec<_>>(),
        [Some(-62), Some(62), Some(63), Some(63), None, Some(51)]
    );
    let fixed = batch
        .column(1)
        .as_any()
        .downcast_ref::<Decimal64Array>()
        .unwrap();
    assert!(fixed.iter().all(|v| v == Some(124)));
    assert_eq!(batch.column(2).null_count(), 6);
    let products = batch.column(3).as_primitive::<Decimal64Type>();
    assert_eq!(
        products.iter().collect::<Vec<_>>(),
        [
            Some(249),
            Some(-249),
            Some(-251),
            Some(-252),
            None,
            Some(-205)
        ]
    );
    assert_eq!(batch.column(4).data_type(), &DataType::Decimal64(8, 2));
    assert_eq!(batch.column(4).null_count(), 6);
    let fixed = batch.column(5).as_primitive::<Decimal64Type>();
    assert!(fixed.iter().all(|v| v == Some(2100)));
    Ok(())
}

#[tokio::test]
async fn signed_scales_and_wide_values() -> Result<()> {
    let ctx = SessionContext::new();
    let wide: Scaled256 = "1234567890123456789012345678901234567890123456789050"
        .parse()
        .unwrap();
    let input = numkit_arrow::encode::<Decimal256Type>(&[Some(wide), None], 76, 0).unwrap();
    ctx.register_batch(
        "big",
        RecordBatch::try_from_iter([("v", Arc::new(input) as ArrayRef)])?,
    )?;
    let ty = DataType::Decimal256(60, -2);
    ctx.register_udf(round_to("hundreds", ty.clone(), Rounding::HalfEven)?);
    let batches = ctx
        .sql("SELECT hundreds(v) FROM big")
        .await?
        .collect()
        .await?;
    let a = batches[0]
        .column(0)
        .as_any()
        .downcast_ref::<Decimal256Array>()
        .unwrap();
    assert_eq!(a.data_type(), &ty);
    let expected: Scaled256 = "1234567890123456789012345678901234567890123456789000"
        .parse()
        .unwrap();
    assert_eq!(numkit_arrow::decode(a).unwrap(), [Some(expected), None]);
    Ok(())
}

#[tokio::test]
async fn invalid_calls_and_execution_failures() -> Result<()> {
    let ctx = session()?;
    assert!(round_to("bad", DataType::Float32, Rounding::Up).is_err());
    assert!(round_to("bad", DataType::Decimal128(39, 0), Rounding::Up).is_err());
    assert!(divide_to("bad", DataType::Decimal64(4, 5), Rounding::Down).is_err());
    assert!(multiply_to("bad", DataType::Decimal32(10, 0), Rounding::Up).is_err());
    assert!(ctx.sql("SELECT line_cost(price) FROM items").await.is_err());
    assert!(
        ctx.sql("SELECT line_cost(price, 3) FROM items")
            .await
            .is_err()
    );
    assert!(ctx.sql("SELECT cents(123) FROM items").await.is_err());
    assert!(
        ctx.sql("SELECT unit_price(price) FROM items")
            .await
            .is_err()
    );
    ctx.register_udf(round_to(
        "narrow",
        DataType::Decimal32(2, 2),
        Rounding::HalfEven,
    )?);
    let err = ctx
        .sql("SELECT narrow(price) FROM items")
        .await?
        .collect()
        .await
        .unwrap_err();
    assert!(err.to_string().contains("row 0"), "{err}");
    let err = ctx
        .sql("SELECT unit_price(price, CAST(0 AS DECIMAL(2,0))) FROM items")
        .await?
        .collect()
        .await
        .unwrap_err();
    assert!(err.to_string().contains("unit_price at row 0"), "{err}");
    // 1.26 × 79 = 99.54 rounds up to 100, outside the declared precision.
    ctx.register_udf(multiply_to(
        "cost",
        DataType::Decimal32(2, 0),
        Rounding::HalfEven,
    )?);
    let err = ctx
        .sql("SELECT cost(price, CAST(79 AS DECIMAL(2, 0))) FROM items")
        .await?
        .collect()
        .await
        .unwrap_err();
    assert!(err.to_string().contains("row 3"), "{err}");
    Ok(())
}

#[test]
fn operation_is_part_of_udf_identity() -> Result<()> {
    fn hash(x: &impl Hash) -> u64 {
        let mut state = DefaultHasher::new();
        x.hash(&mut state);
        state.finish()
    }
    let ty = DataType::Decimal128(12, 2);
    let mul = multiply_to("f", ty.clone(), Rounding::HalfEven)?;
    let div = divide_to("f", ty.clone(), Rounding::HalfEven)?;
    let same = multiply_to("f", ty, Rounding::HalfEven)?;
    assert_eq!(mul.signature(), div.signature());
    assert_ne!(mul, div);
    assert_ne!(hash(&mul), hash(&div));
    assert_eq!(mul, same);
    assert_eq!(hash(&mul), hash(&same));
    Ok(())
}

#[tokio::test]
async fn group_products_of_sliced_columns() -> Result<()> {
    let ctx = SessionContext::new();
    let x = Decimal32Array::from(vec![
        Some(99),
        Some(-15),
        Some(-5),
        Some(5),
        Some(15),
        Some(-15),
        None,
        Some(15),
    ])
    .with_precision_and_scale(2, -1)?;
    let y = Decimal128Array::from(vec![
        None,
        None,
        Some(100),
        Some(100),
        Some(100),
        Some(100),
        Some(-110),
        Some(100),
        None,
    ])
    .with_precision_and_scale(4, 2)?;
    ctx.register_batch(
        "pairs",
        RecordBatch::try_from_iter([
            ("x", Arc::new(x.slice(1, 7)) as ArrayRef),
            ("y", Arc::new(y.slice(2, 7)) as ArrayRef),
        ])?,
    )?;
    let output = DataType::Decimal32(3, -2);
    ctx.register_udf(multiply_to(
        "bucket",
        output.clone(),
        Rounding::HalfCeiling,
    )?);
    let batches = ctx
        .sql(
            "SELECT bucket(x,y) AS k, COUNT(*) AS n FROM pairs
         GROUP BY bucket(x,y) ORDER BY k NULLS LAST",
        )
        .await?
        .collect()
        .await?;
    let mut rows = Vec::new();
    for batch in batches {
        let k = batch.column(0).as_primitive::<Decimal32Type>();
        assert_eq!(k.data_type(), &output);
        let n = batch.column(1).as_primitive::<Int64Type>();
        rows.extend(k.iter().zip(n.values().iter().copied()));
    }
    // Negative and positive half-hundreds tie toward positive infinity.
    assert_eq!(
        rows,
        [
            (Some(-1), 1),
            (Some(0), 1),
            (Some(1), 1),
            (Some(2), 2),
            (None, 2)
        ]
    );
    Ok(())
}

#[tokio::test]
async fn full_width_product_rounds_once() -> Result<()> {
    let ctx = SessionContext::new();
    // x = 3×10^73 + 0.01, y = 21 + 10^-74. Their product is
    // q + 0.51 + 10^-76 for even q = 63×10^73. Fitting the product
    // to Scaled256 would leave q + 0.5 and create a false tie.
    let zeros = "0".repeat(73);
    let x: Scaled256 = format!("3{zeros}.01").parse().unwrap();
    let y: Scaled256 = format!("21.{zeros}1").parse().unwrap();
    let q: Scaled256 = format!("63{zeros}").parse().unwrap();
    let expected: Scaled256 = format!("63{}1", "0".repeat(72)).parse().unwrap();
    let mode = Rounding::HalfEven;
    assert_eq!(x.checked_mul(y, mode).unwrap().rescale(0, mode).unwrap(), q);
    let xs = numkit_arrow::encode::<Decimal256Type>(
        &[None, Some(x), Some(x.checked_neg().unwrap())],
        76,
        2,
    )
    .unwrap();
    let ys = numkit_arrow::encode::<Decimal256Type>(&[Some(y); 3], 76, 74).unwrap();
    ctx.register_batch(
        "wide",
        RecordBatch::try_from_iter([
            ("x", Arc::new(xs) as ArrayRef),
            ("y", Arc::new(ys) as ArrayRef),
        ])?,
    )?;
    let output = DataType::Decimal256(76, 0);
    ctx.register_udf(multiply_to("units", output.clone(), mode)?);
    let batches = ctx
        .sql("SELECT units(x,y) FROM wide")
        .await?
        .collect()
        .await?;
    let a = batches[0].column(0).as_primitive::<Decimal256Type>();
    assert_eq!(a.data_type(), &output);
    assert_eq!(
        numkit_arrow::decode(a).unwrap(),
        [None, Some(expected), Some(expected.checked_neg().unwrap())]
    );
    let err = ctx
        .sql("SELECT units(x,x) FROM wide")
        .await?
        .collect()
        .await
        .unwrap_err();
    assert!(err.to_string().contains("units at row 1"), "{err}");
    Ok(())
}

/// Slice past an invalid coefficient and keep a null/zero row first.
/// Multiple stages fail in the same batch. Only the earliest visible row
/// may be reported, regardless of the operand or failing check.
async fn competing_failures(query: &str, x: [Option<i64>; 4], y: [i32; 4]) -> Result<String> {
    let ctx = SessionContext::new();
    let mut left = vec![Some(10_000), None, Some(10_000)];
    left.extend(x);
    let mut right = vec![100, 100, 100];
    right.extend(y);
    let a = Decimal64Array::from(left)
        .with_precision_and_scale(3, 1)?
        .slice(3, 4);
    let b = Decimal32Array::from(right)
        .with_precision_and_scale(2, 0)?
        .slice(3, 4);
    ctx.register_batch(
        "inputs",
        RecordBatch::try_from_iter([
            ("x", Arc::new(a) as ArrayRef),
            ("y", Arc::new(b) as ArrayRef),
        ])?,
    )?;
    let mode = Rounding::HalfEven;
    let ty = DataType::Decimal32(2, 0);
    ctx.register_udf(round_to("units", ty.clone(), mode)?);
    ctx.register_udf(multiply_to("product_at", ty.clone(), mode)?);
    ctx.register_udf(divide_to("ratio_at", ty, mode)?);
    let sql = format!("SELECT {query} FROM inputs");
    let Err(error) = ctx.sql(&sql).await?.collect().await else {
        return datafusion_common::exec_err!("expected {sql} to fail");
    };
    Ok(error.to_string())
}

#[tokio::test]
async fn earlier_precision_overflow_precedes_division_by_zero() -> Result<()> {
    // 99.5 rounds to 100, which exceeds two digits. A later divisor is zero.
    let x = [None, Some(12), Some(995), Some(15)];
    let error = competing_failures("ratio_at(x,y)", x, [0, 1, 1, 0]).await?;
    assert!(
        error.contains("ratio_at at row 2: output Decimal32(2, 0)"),
        "{error}"
    );
    Ok(())
}

#[tokio::test]
async fn early_arithmetic_precedes_malformed_input() -> Result<()> {
    let x = [None, Some(12), Some(995), Some(1000)];
    for (query, expected, y) in [
        ("units(x)", "units at row 2: output", [0, 1, 1, 1]),
        (
            "product_at(x,y)",
            "product_at at row 2: output",
            [0, 1, 1, 1],
        ),
        (
            "ratio_at(x,y)",
            "ratio_at at row 2: division by zero",
            [0, 1, 0, 1],
        ),
    ] {
        let error = competing_failures(query, x, y).await?;
        assert!(error.contains(expected), "{error}");
    }
    Ok(())
}

#[tokio::test]
async fn malformed_operands_follow_row_then_argument_order() -> Result<()> {
    // A null x still requires a present y to match its own metadata.
    let x = [None, Some(12), None, Some(1000)];
    let error = competing_failures("product_at(x,y)", x, [0, 1, 100, 1]).await?;
    assert!(error.contains("product_at at row 2: input 2"), "{error}");
    let x = [None, Some(12), Some(1000), None];
    let error = competing_failures("product_at(x,y)", x, [0, 1, 100, 1]).await?;
    assert!(error.contains("product_at at row 2: input 1"), "{error}");
    Ok(())
}

#[tokio::test]
async fn grouped_extreme_negative_scales_on_slices() -> Result<()> {
    let ctx = SessionContext::new();
    // At equal scale the powers of ten cancel, even at the signed limit.
    let x = Decimal64Array::from(vec![
        Some(1000),
        None,
        Some(1000),
        None,
        Some(-15),
        Some(-5),
        Some(15),
        Some(25),
        Some(5),
        None,
        Some(15),
    ])
    .with_precision_and_scale(2, i8::MIN)?
    .slice(3, 8);
    let y = Decimal32Array::from(vec![100, 0, 10, 10, 10, 10, 10, 0, 10])
        .with_precision_and_scale(2, i8::MIN)?
        .slice(1, 8);
    ctx.register_batch(
        "signed_inputs",
        RecordBatch::try_from_iter([
            ("x", Arc::new(x) as ArrayRef),
            ("y", Arc::new(y) as ArrayRef),
        ])?,
    )?;
    ctx.register_udf(divide_to(
        "whole_ratio",
        DataType::Decimal32(2, 0),
        Rounding::HalfEven,
    )?);
    let batches = ctx
        .sql(
            "SELECT whole_ratio(x,y) AS k, COUNT(*) AS n FROM signed_inputs
             GROUP BY k ORDER BY k NULLS LAST",
        )
        .await?
        .collect()
        .await?;
    let mut result = Vec::new();
    for batch in batches {
        let key = batch.column(0).as_primitive::<Decimal32Type>();
        let count = batch.column(1).as_primitive::<Int64Type>();
        result.extend(key.iter().zip(count.values().iter().copied()));
    }
    assert_eq!(
        result,
        [(Some(-2), 1), (Some(0), 2), (Some(2), 3), (None, 2)]
    );
    Ok(())
}
