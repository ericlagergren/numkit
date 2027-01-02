//! Decimal rounding functions for Apache DataFusion.
//!
//! Build a UDF for each rounding policy and register it with a session.
//! Argument scales may differ. No input is cast to the output scale before
//! arithmetic, so products and quotients are rounded just once.
//!
//! ```
//! use arrow_schema::DataType;
//! use datafusion::prelude::SessionContext;
//! use numkit::Rounding;
//! use numkit_datafusion::{divide_to, multiply_to, round_to};
//!
//! let cx = SessionContext::new();
//! let cents = DataType::Decimal128(18, 2);
//! cx.register_udf(round_to("cents", cents.clone(), Rounding::HalfEven)?);
//! cx.register_udf(multiply_to("line_cost", cents.clone(), Rounding::HalfEven)?);
//! cx.register_udf(divide_to("unit_price", cents, Rounding::HalfUp)?);
//! # Ok::<(), datafusion_common::DataFusionError>(())
//! ```

use std::{
    hash::{Hash, Hasher},
    mem::discriminant,
    sync::Arc,
};

use arrow_array::{
    Array, ArrayRef, Decimal32Array, Decimal64Array, Decimal128Array, Decimal256Array,
    types::{
        Decimal32Type, Decimal64Type, Decimal128Type, Decimal256Type,
        validate_decimal_precision_and_scale,
    },
};
use arrow_schema::DataType;
use datafusion_common::{DataFusionError, Result, ScalarValue, exec_err, plan_err};
use datafusion_expr::{
    ColumnarValue, ScalarFunctionArgs, ScalarUDF, ScalarUDFImpl, Signature, TypeSignature,
    Volatility,
};
use numkit::{Rounding, Scaled256};

/// Construct a unary SQL function rounding a decimal to the output scale.
///
/// # Errors
///
/// Rejects non-decimal or invalid Arrow output types.
pub fn round_to(name: &str, output: DataType, mode: Rounding) -> Result<ScalarUDF> {
    function(name, output, mode, Operation::Round)
}

/// Construct a binary SQL function multiplying decimals and rounding
/// the exact product once at the output scale. The inputs can have
/// different widths and signed scales. Nulls propagate. A rounded
/// result outside the declared precision fails the query.
///
/// # Errors
///
/// Rejects non-decimal or invalid Arrow output types.
pub fn multiply_to(name: &str, output: DataType, mode: Rounding) -> Result<ScalarUDF> {
    function(name, output, mode, Operation::Multiply)
}

/// Construct a binary SQL function dividing decimals at the output scale.
/// Nulls propagate before division, including a null divided by zero.
/// A non-null zero divisor or an overflowing result fails the query.
///
/// # Errors
///
/// Rejects non-decimal or invalid Arrow output types.
pub fn divide_to(name: &str, output: DataType, mode: Rounding) -> Result<ScalarUDF> {
    function(name, output, mode, Operation::Divide)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Operation {
    Round,
    Multiply,
    Divide,
}

fn function(
    name: &str,
    output: DataType,
    mode: Rounding,
    operation: Operation,
) -> Result<ScalarUDF> {
    validate(&output)?;
    let arity = match operation {
        Operation::Round => 1,
        Operation::Multiply | Operation::Divide => 2,
    };
    Ok(ScalarUDF::from(DecimalFunction {
        name: name.to_owned(),
        output,
        mode,
        operation,
        signature: Signature::any(arity, Volatility::Immutable),
    }))
}

fn validate(ty: &DataType) -> Result<()> {
    match *ty {
        DataType::Decimal32(p, s) => validate_decimal_precision_and_scale::<Decimal32Type>(p, s),
        DataType::Decimal64(p, s) => validate_decimal_precision_and_scale::<Decimal64Type>(p, s),
        DataType::Decimal128(p, s) => validate_decimal_precision_and_scale::<Decimal128Type>(p, s),
        DataType::Decimal256(p, s) => validate_decimal_precision_and_scale::<Decimal256Type>(p, s),
        _ => return plan_err!("expected a decimal, got {ty}"),
    }
    .map_err(|e| DataFusionError::Plan(e.to_string()))
}

#[derive(Debug, PartialEq, Eq)]
struct DecimalFunction {
    name: String,
    output: DataType,
    mode: Rounding,
    operation: Operation,
    signature: Signature,
}

// numkit rounding modes are fieldless but do not implement Hash.
impl Hash for DecimalFunction {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.name.hash(state);
        self.output.hash(state);
        discriminant(&self.mode).hash(state);
        self.operation.hash(state);
        self.signature.hash(state);
    }
}

type Rows<'a> = Box<dyn ExactSizeIterator<Item = Result<Option<Scaled256>>> + 'a>;

impl DecimalFunction {
    fn conversion_error(&self, column: &str, error: numkit_arrow::Error) -> DataFusionError {
        DataFusionError::Execution(match error.row {
            Some(row) => format!(
                "{} at row {row}: {column} {}: {}",
                self.name, error.data_type, error.source
            ),
            None => format!("{}: {column}: {error}", self.name),
        })
    }

    fn decode<'a>(&'a self, input: &'a ArrayRef, column: &'static str) -> Result<Rows<'a>> {
        let failure = move |e| self.conversion_error(column, e);
        macro_rules! read {
            ($ty:ty) => {{
                let Some(array) = input.as_any().downcast_ref::<$ty>() else {
                    return exec_err!("unexpected physical array for {}", input.data_type());
                };
                let iter = numkit_arrow::decode_iter(array).map_err(failure)?;
                Box::new(iter.map(move |row| row.map_err(failure)))
            }};
        }
        Ok(match input.data_type() {
            DataType::Null => Box::new((0..input.len()).map(|_| Ok(None))),
            DataType::Decimal32(..) => read!(Decimal32Array),
            DataType::Decimal64(..) => read!(Decimal64Array),
            DataType::Decimal128(..) => read!(Decimal128Array),
            DataType::Decimal256(..) => read!(Decimal256Array),
            ty => return exec_err!("expected decimal, got {ty}"),
        })
    }

    fn encode(
        &self,
        rows: impl ExactSizeIterator<Item = Result<Option<Scaled256>>>,
    ) -> Result<ArrayRef> {
        let failure = |e| self.conversion_error("output", e);
        macro_rules! write {
            ($ty:ty, $p:expr, $s:expr) => {{
                let mut builder =
                    numkit_arrow::DecimalBuilder::<$ty>::with_capacity(rows.len(), $p, $s)
                        .map_err(failure)?;
                for row in rows {
                    builder.append(row?.as_ref()).map_err(failure)?;
                }
                Arc::new(builder.finish())
            }};
        }
        Ok(match self.output {
            DataType::Decimal32(p, s) => write!(Decimal32Type, p, s),
            DataType::Decimal64(p, s) => write!(Decimal64Type, p, s),
            DataType::Decimal128(p, s) => write!(Decimal128Type, p, s),
            DataType::Decimal256(p, s) => write!(Decimal256Type, p, s),
            _ => return exec_err!("expected decimal, got {}", self.output),
        })
    }
}

impl ScalarUDFImpl for DecimalFunction {
    fn name(&self) -> &str {
        &self.name
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, args: &[DataType]) -> Result<DataType> {
        // Signature::any preserves every input scale. Reject other types
        // at planning time instead of silently coercing through a float.
        if self.signature.type_signature != TypeSignature::Any(args.len()) {
            return plan_err!("wrong number of arguments to {}", self.name);
        }
        for arg in args {
            if arg != &DataType::Null {
                validate(arg)?;
            }
        }
        Ok(self.output.clone())
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> Result<ColumnarValue> {
        if self.signature.type_signature != TypeSignature::Any(args.args.len()) {
            return exec_err!("wrong number of arguments to {}", self.name);
        }
        let scalar = args
            .args
            .iter()
            .all(|x| matches!(x, ColumnarValue::Scalar(_)));
        let inputs = ColumnarValue::values_to_arrays(&args.args)?;
        // Dividing by one rounds a single value or a full-width product.
        // Fitting the product to Scaled256 first could round twice.
        let one = Scaled256::from_i128(1, 0);
        let (lhs, rhs): (Rows<'_>, Rows<'_>) = match inputs.as_slice() {
            [a] => (
                self.decode(a, "input 1")?,
                Box::new((0..a.len()).map(|_| Ok(Some(one)))),
            ),
            [a, b] => (self.decode(a, "input 1")?, self.decode(b, "input 2")?),
            _ => return exec_err!("{} expects one or two arguments", self.name),
        };
        let scale = match self.output {
            DataType::Decimal32(_, s)
            | DataType::Decimal64(_, s)
            | DataType::Decimal128(_, s)
            | DataType::Decimal256(_, s) => i32::from(s),
            _ => return exec_err!("expected decimal output"),
        };
        // Validate both inputs, then compute and encode each result before
        // reading the next row. A later error must not mask an earlier one.
        let rows = lhs.zip(rhs).enumerate().map(|(row, (left, right))| {
            let (Some(a), Some(b)) = (left?, right?) else {
                return Ok(None);
            };
            let result = match self.operation {
                Operation::Multiply => a.checked_mul_div_to(b, one, scale, self.mode),
                Operation::Round | Operation::Divide => a.checked_div_to(b, scale, self.mode),
            };
            result
                .map(Some)
                .map_err(|e| DataFusionError::Execution(format!("{} at row {row}: {e}", self.name)))
        });
        let result = self.encode(rows)?;
        if scalar {
            Ok(ColumnarValue::Scalar(ScalarValue::try_from_array(
                &result, 0,
            )?))
        } else {
            Ok(ColumnarValue::Array(result))
        }
    }
}
