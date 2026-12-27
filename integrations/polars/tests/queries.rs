//! LazyFrame planning, scalar broadcasting, grouping and error handling.

use numkit::Rounding;
use numkit_polars::{divide_to, round_to};
use polars_core::prelude::{
    Column, DataFrame, DataType, Int128Chunked, IntoColumn, NewChunkedArray, PolarsResult, Scalar,
};
use polars_lazy::prelude::{IntoLazy, col, lit};

fn column(name: &str, scale: usize, values: &[Option<i128>]) -> PolarsResult<Column> {
    Ok(
        Int128Chunked::from_iter_options(name.into(), values.iter().copied())
            .into_decimal(38, scale)?
            .into_column(),
    )
}

fn prices() -> PolarsResult<DataFrame> {
    let price = column(
        "price",
        3,
        &[
            Some(-1245),
            Some(1245),
            Some(1255),
            Some(1260),
            None,
            Some(1025),
        ],
    )?;
    let units = column(
        "units",
        1,
        &[Some(10), Some(10), Some(20), Some(20), Some(0), None],
    )?;
    DataFrame::new(6, vec![price, units])
}

fn values(frame: &DataFrame, name: &str) -> PolarsResult<Vec<Option<i128>>> {
    let column = frame.column(name)?.decimal()?;
    Ok((0..column.len())
        .map(|i| column.physical().get(i))
        .collect())
}

#[test]
fn nullable_mixed_scales() -> PolarsResult<()> {
    let mut query = prices()?.lazy().select([
        round_to(col("price"), 8, 2, Rounding::HalfEven),
        divide_to(col("price"), col("units"), 8, 2, Rounding::HalfUp).alias("unit_price"),
    ]);
    let schema = query.collect_schema()?;
    let actual = query.collect()?;
    for name in ["price", "unit_price"] {
        assert_eq!(schema.get(name), Some(&DataType::Decimal(8, 2)));
        assert_eq!(actual.column(name)?.dtype(), &DataType::Decimal(8, 2));
    }
    assert_eq!(
        values(&actual, "price")?,
        [Some(-124), Some(124), Some(126), Some(126), None, Some(102)]
    );
    assert_eq!(
        values(&actual, "unit_price")?,
        [Some(-125), Some(125), Some(63), Some(63), None, None]
    );
    Ok(())
}

#[test]
fn grouped_buckets() -> PolarsResult<()> {
    let result = prices()?
        .lazy()
        .group_by_stable([round_to(col("price"), 8, 2, Rounding::HalfEven).alias("bucket")])
        .agg([col("price").len().alias("n")])
        .collect()?;
    assert_eq!(
        values(&result, "bucket")?,
        [Some(-124), Some(124), Some(126), None, Some(102)]
    );
    let counts = result
        .column("n")?
        .u32()?
        .into_no_null_iter()
        .collect::<Vec<_>>();
    assert_eq!(counts, [1, 1, 2, 1, 1]);
    Ok(())
}

#[test]
fn scalar_broadcast_and_empty() -> PolarsResult<()> {
    let two = lit(Scalar::new_decimal(2, 1, 0));
    let exprs = [
        divide_to(col("price"), two.clone(), 8, 2, Rounding::HalfUp).alias("half"),
        divide_to(two, col("price"), 8, 2, Rounding::HalfEven).alias("reverse"),
    ];
    let result = prices()?.lazy().select(exprs.clone()).collect()?;
    assert_eq!(
        values(&result, "half")?,
        [Some(-62), Some(62), Some(63), Some(63), None, Some(51)]
    );
    assert_eq!(
        values(&result, "reverse")?,
        [Some(-161), Some(161), Some(159), Some(159), None, Some(195)]
    );
    let empty = DataFrame::new(0, vec![column("price", 3, &[])?])?;
    let result = empty.lazy().select(exprs).collect()?;
    assert_eq!(result.height(), 0);
    assert_eq!(result.column("half")?.dtype(), &DataType::Decimal(8, 2));
    Ok(())
}

#[test]
fn wide_and_multi_chunk() -> PolarsResult<()> {
    let value = 10_i128.pow(38) - 1;
    let mut data = DataFrame::new(2, vec![column("price", 0, &[Some(value), None])?])?;
    data.vstack_mut(&data.clone())?;
    let result = data
        .lazy()
        .select([divide_to(
            col("price"),
            lit(Scalar::new_decimal(3, 1, 0)),
            38,
            0,
            Rounding::HalfEven,
        )])
        .collect()?;
    assert_eq!(
        values(&result, "price")?,
        [Some(value / 3), None, Some(value / 3), None]
    );
    Ok(())
}

#[test]
fn reject_non_decimal_invalid_metadata_and_overflow() -> PolarsResult<()> {
    for e in [
        round_to(col("price"), 39, 2, Rounding::HalfUp),
        round_to(col("price"), 2, 3, Rounding::HalfEven),
        round_to(lit(1i32), 8, 2, Rounding::HalfEven),
    ] {
        assert!(prices()?.lazy().select([e]).collect_schema().is_err());
    }
    let overflow = round_to(col("price"), 2, 2, Rounding::HalfEven);
    let zero = divide_to(
        col("price"),
        lit(Scalar::new_decimal(0, 2, 0)),
        8,
        2,
        Rounding::HalfEven,
    );
    for e in [overflow, zero] {
        let err = prices()?.lazy().select([e]).collect().unwrap_err();
        assert!(err.to_string().contains("row 0"), "{err}");
    }
    Ok(())
}

#[test]
fn reject_invalid_input_coefficient_before_rounding() -> PolarsResult<()> {
    let input = Int128Chunked::from_iter_options("v".into(), [Some(1234)].into_iter())
        .into_decimal_unchecked(3, 2)
        .into_column();
    let result = DataFrame::new(1, vec![input])?
        .lazy()
        .select([round_to(col("v"), 8, 0, Rounding::Down)])
        .collect();
    assert!(
        result
            .unwrap_err()
            .to_string()
            .contains("invalid decimal input")
    );
    Ok(())
}
