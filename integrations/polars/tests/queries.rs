//! LazyFrame planning, scalar broadcasting, grouping and error handling.

use numkit::{Rounding, Scaled128};
use numkit_polars::{divide_to, multiply_to, round_to};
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
        multiply_to(col("price"), col("units"), 8, 2, Rounding::HalfEven).alias("cost"),
        multiply_to(col("price"), col("units"), 8, 2, Rounding::HalfUp).alias("cost_up"),
    ]);
    let schema = query.collect_schema()?;
    let actual = query.collect()?;
    for name in ["price", "unit_price", "cost", "cost_up"] {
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
    assert_eq!(
        values(&actual, "cost")?,
        [Some(-124), Some(124), Some(251), Some(252), None, None]
    );
    assert_eq!(
        values(&actual, "cost_up")?,
        [Some(-125), Some(125), Some(251), Some(252), None, None]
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
    let cost = multiply_to(col("price"), col("units"), 8, 0, Rounding::HalfEven);
    let result = prices()?
        .lazy()
        .group_by_stable([cost.alias("bucket")])
        .agg([col("price").len().alias("n")])
        .collect()?;
    assert_eq!(
        values(&result, "bucket")?,
        [Some(-1), Some(1), Some(3), None]
    );
    let counts = result
        .column("n")?
        .u32()?
        .into_no_null_iter()
        .collect::<Vec<_>>();
    assert_eq!(counts, [1, 1, 2, 2]);
    Ok(())
}

#[test]
fn scalar_broadcast_and_empty() -> PolarsResult<()> {
    let two = lit(Scalar::new_decimal(2, 1, 0));
    let exprs = [
        multiply_to(col("price"), two.clone(), 8, 2, Rounding::HalfEven).alias("right"),
        multiply_to(two.clone(), col("price"), 8, 2, Rounding::HalfEven).alias("left"),
        divide_to(col("price"), two.clone(), 8, 2, Rounding::HalfUp).alias("half"),
        divide_to(two, col("price"), 8, 2, Rounding::HalfEven).alias("reverse"),
    ];
    let result = prices()?.lazy().select(exprs.clone()).collect()?;
    for name in ["left", "right"] {
        assert_eq!(
            values(&result, name)?,
            [Some(-249), Some(249), Some(251), Some(252), None, Some(205)]
        );
    }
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
    assert_eq!(result.column("left")?.dtype(), &DataType::Decimal(8, 2));
    assert_eq!(result.column("right")?.dtype(), &DataType::Decimal(8, 2));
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
fn product_rounds_once_across_sliced_chunks() -> PolarsResult<()> {
    // x = 3×10^35 + 0.01, y = 21 + 10^-36. Their product is
    // q + 0.51 + 10^-38 for even q = 63×10^35. Rounding it first
    // to fit Scaled128 leaves q + 0.5 and creates a false tie.
    let x = 3 * 10_i128.pow(37) + 1;
    let y = 21 * 10_i128.pow(36) + 1;
    let q = 63 * 10_i128.pow(35);
    let mode = Rounding::HalfEven;
    let fitted = Scaled128::new(x, 2)
        .checked_mul(Scaled128::new(y, 36), mode)
        .unwrap();
    assert_eq!(fitted.rescale(0, mode).unwrap().coefficient(), q);

    let xs = column("x", 2, &[Some(0), None, Some(x), Some(-x)])?;
    let ys = column("y", 36, &[None, Some(y), Some(y), Some(y)])?;
    let mut data = DataFrame::new(4, vec![xs, ys])?.slice(1, 3);
    data.vstack_mut(&data.clone())?;
    let result = data
        .clone()
        .lazy()
        .select([multiply_to(col("x"), col("y"), 38, 0, mode)])
        .collect()?;
    let expected = [None, Some(q + 1), Some(-q - 1)];
    assert_eq!(values(&result, "x")?, expected.repeat(2));

    let err = data
        .lazy()
        .select([multiply_to(col("x"), col("x"), 38, 0, mode)])
        .collect()
        .unwrap_err();
    assert!(err.to_string().contains("row 1"), "{err}");
    Ok(())
}

#[test]
fn tiny_products_and_typed_null() -> PolarsResult<()> {
    let data = DataFrame::new(3, vec![column("x", 38, &[Some(1), Some(-1), None])?])?;
    let tiny = lit(Scalar::new_decimal(1, 38, 38));
    let missing = lit(Scalar::null(DataType::Decimal(4, 1)));
    let result = data
        .lazy()
        .select([
            multiply_to(col("x"), tiny.clone(), 38, 38, Rounding::Floor).alias("lo"),
            multiply_to(col("x"), tiny, 38, 38, Rounding::Ceiling).alias("hi"),
            multiply_to(missing, col("x"), 4, 1, Rounding::Up).alias("missing"),
        ])
        .collect()?;
    assert_eq!(values(&result, "lo")?, [Some(0), Some(-1), None]);
    assert_eq!(values(&result, "hi")?, [Some(1), Some(0), None]);
    assert_eq!(values(&result, "missing")?, [None; 3]);
    assert_eq!(result.column("missing")?.dtype(), &DataType::Decimal(4, 1));
    Ok(())
}

#[test]
fn reject_non_decimal_invalid_metadata_and_overflow() -> PolarsResult<()> {
    for e in [
        round_to(col("price"), 39, 2, Rounding::HalfUp),
        round_to(col("price"), 2, 3, Rounding::HalfEven),
        round_to(lit(1i32), 8, 2, Rounding::HalfEven),
        multiply_to(col("price"), col("units"), 2, 3, Rounding::Down),
        multiply_to(col("price"), lit(1i32), 8, 2, Rounding::Floor),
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
    // 1.26 × 79 rounds up to 100 and overflows the declared precision.
    let factor = lit(Scalar::new_decimal(79, 2, 0));
    let product = multiply_to(col("price"), factor, 2, 0, Rounding::HalfEven);
    let err = prices()?.lazy().select([product]).collect().unwrap_err();
    assert!(
        err.to_string().contains("row 3 exceeds precision 2"),
        "{err}"
    );
    Ok(())
}

#[test]
fn reject_invalid_input_coefficient_before_rounding() -> PolarsResult<()> {
    let input = Int128Chunked::from_iter_options("v".into(), [Some(1234)].into_iter())
        .into_decimal_unchecked(3, 2)
        .into_column();
    let frame = DataFrame::new(1, vec![input])?;
    let zero = lit(Scalar::new_decimal(0, 1, 0));
    for expr in [
        round_to(col("v"), 8, 0, Rounding::Down),
        multiply_to(zero, col("v"), 8, 0, Rounding::Down),
    ] {
        let err = frame.clone().lazy().select([expr]).collect().unwrap_err();
        assert!(err.to_string().contains("invalid decimal input"), "{err}");
    }
    Ok(())
}
