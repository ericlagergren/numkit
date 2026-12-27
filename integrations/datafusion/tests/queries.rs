//! Exercise actual SQL planning, grouping, constant folding and execution.

use std::sync::Arc;

use arrow_array::{
    Array, ArrayRef, Decimal32Array, Decimal64Array, Decimal128Array, Decimal256Array, Int64Array,
    RecordBatch, types::Decimal256Type,
};
use arrow_schema::DataType;
use datafusion::prelude::SessionContext;
use datafusion_common::Result;
use numkit::{Rounding, Scaled256};
use numkit_datafusion::{divide_to, round_to};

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
    ctx.register_udf(divide_to("unit_price", cents, Rounding::HalfUp)?);
    Ok(ctx)
}

#[tokio::test]
async fn nullable_mixed_scales() -> Result<()> {
    let ctx = session()?;
    let df = ctx
        .sql("SELECT cents(price), unit_price(price, units) FROM items")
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
         cents(CAST(1.245 AS DECIMAL(4, 3))), cents(NULL) FROM items",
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
    Ok(())
}
