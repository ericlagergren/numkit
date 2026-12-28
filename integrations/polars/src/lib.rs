//! Elementwise Polars expressions for decimal rounding, multiplication and division.
//!
//! All expressions preserve input nulls. They report precision overflow
//! and a non-null zero divisor as query errors.
//!
//! ```
//! use numkit::Rounding;
//! use numkit_polars::{divide_to, multiply_to, round_to};
//! use polars_lazy::prelude::col;
//!
//! let price = round_to(col("price"), 18, 2, Rounding::HalfEven);
//! let line_cost = multiply_to(col("price"), col("units"), 18, 2, Rounding::HalfEven);
//! let unit_price = divide_to(col("price"), col("units"), 18, 2, Rounding::HalfUp);
//! ```

use numkit::{Rounding, Scaled128};
use polars_core::prelude::{
    Column, DataType, DecimalChunked, Field, Int128Chunked, IntoColumn, NewChunkedArray,
    PolarsError, PolarsResult,
};
use polars_lazy::prelude::{Expr, map_multiple};

/// Round a decimal to the declared output scale. The planner checks
/// 1 ≤ precision ≤ 38 and 0 ≤ scale ≤ precision.
pub fn round_to(value: Expr, precision: usize, scale: usize, mode: Rounding) -> Expr {
    build(Operation::Round, &[value], precision, scale, mode)
}

/// Multiply two decimals, rounding the full product once at the output
/// scale. A scalar operand broadcasts across the other column. The
/// exact product may exceed 128 bits if the rounded coefficient fits
/// the output precision. Output metadata follows [round_to].
pub fn multiply_to(lhs: Expr, rhs: Expr, precision: usize, scale: usize, mode: Rounding) -> Expr {
    build(Operation::Multiply, &[lhs, rhs], precision, scale, mode)
}

/// Divide two decimals, rounding the exact quotient once to the output
/// scale. A scalar operand broadcasts across the other column. Output
/// metadata follows [round_to].
pub fn divide_to(
    numerator: Expr,
    denominator: Expr,
    precision: usize,
    scale: usize,
    mode: Rounding,
) -> Expr {
    build(
        Operation::Divide,
        &[numerator, denominator],
        precision,
        scale,
        mode,
    )
}

#[derive(Clone, Copy)]
enum Operation {
    Round,
    Multiply,
    Divide,
}

fn validate(ty: &DataType) -> PolarsResult<()> {
    match ty {
        DataType::Decimal(p, s) if (1..=38).contains(p) && s <= p => Ok(()),
        _ => Err(PolarsError::InvalidOperation(
            format!("expected a valid decimal, got {ty}").into(),
        )),
    }
}

fn build(op: Operation, inputs: &[Expr], p: usize, s: usize, mode: Rounding) -> Expr {
    map_multiple(
        move |columns| evaluate(op, columns, p, s, mode),
        inputs,
        move |_, fields| {
            let Some(first) = fields.first() else {
                return Err(PolarsError::InvalidOperation(
                    "missing decimal input".into(),
                ));
            };
            for f in fields {
                validate(f.dtype())?;
            }
            let output = DataType::Decimal(p, s);
            validate(&output)?;
            Ok(Field::new(first.name().clone(), output))
        },
    )
}

fn evaluate(
    op: Operation,
    columns: &[Column],
    p: usize,
    s: usize,
    mode: Rounding,
) -> PolarsResult<Column> {
    validate(&DataType::Decimal(p, s))?;
    for column in columns {
        validate(column.dtype())?;
    }
    let (a, b) = match (op, columns) {
        (Operation::Round, [x]) => (x, None),
        (Operation::Multiply | Operation::Divide, [x, y]) => (x, Some(y.decimal()?)),
        _ => {
            return Err(PolarsError::InvalidOperation(
                "wrong number of decimal inputs".into(),
            ));
        }
    };
    let name = a.name().clone();
    let a = a.decimal()?;
    let n = match b {
        Some(b) if a.len() == 1 => b.len(),
        Some(b) if b.len() != 1 && b.len() != a.len() => {
            return Err(PolarsError::ShapeMismatch(
                "decimal column lengths differ".into(),
            ));
        }
        _ => a.len(),
    };
    let bound = 10u128.pow(p as u32);
    let a_bound = 10u128.pow(a.precision() as u32);
    let b = b.map(|d| (d, 10u128.pow(d.precision() as u32)));
    let one = Scaled128::new(1, 0);
    let mut output = Vec::with_capacity(n);
    for row in 0..n {
        let read = |d: &DecimalChunked, limit: u128| -> PolarsResult<_> {
            let coefficient = d.physical().get(if d.len() == 1 { 0 } else { row });
            if coefficient.is_some_and(|v| v.unsigned_abs() >= limit) {
                return Err(PolarsError::ComputeError(
                    format!("invalid decimal input at row {row}").into(),
                ));
            }
            Ok(coefficient.map(|v| Scaled128::new(v, d.scale() as i32)))
        };
        let x = read(a, a_bound)?;
        let y = match b {
            Some((d, limit)) => read(d, limit)?,
            None => Some(one),
        };
        let (Some(x), Some(y)) = (x, y) else {
            output.push(None);
            continue;
        };
        let result = match op {
            Operation::Round => x.rescale(s as i32, mode),
            // Dividing by one rounds the full product directly at s.
            Operation::Multiply => x.checked_mul_div_to(y, one, s as i32, mode),
            Operation::Divide => x.checked_div_to(y, s as i32, mode),
        }
        .map_err(|e| PolarsError::ComputeError(format!("decimal at row {row}: {e}").into()))?;
        if result.coefficient().unsigned_abs() >= bound {
            return Err(PolarsError::ComputeError(
                format!("decimal at row {row} exceeds precision {p}").into(),
            ));
        }
        output.push(Some(result.coefficient()));
    }
    Ok(Int128Chunked::from_iter_options(name, output.into_iter())
        .into_decimal(p, s)?
        .into_column())
}
