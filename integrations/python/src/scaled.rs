//! A bounded decimal with a signed coefficient and a signed scale.

use numkit::{ConversionError, Rounding, Scaled128, Status};
use pyo3::{
    Bound, IntoPyObjectExt, Py, PyAny, PyResult, Python,
    basic::CompareOp,
    exceptions::{
        PyArithmeticError, PyOverflowError, PyTypeError, PyValueError, PyZeroDivisionError,
    },
    pyclass, pymethods,
    types::{PyAnyMethods, PyInt, PyType},
};

use crate::{
    DECIMAL,
    context::PyContext,
    current,
    decimal::{self, PyDecimal},
    integer, operand,
};

/// A signed 128-bit coefficient times ten to the negative signed 32-bit scale.
/// Operations use the numkit rounding mode and traps, independent of
/// context precision and exponent limits.
#[pyclass(name = "Scaled128", module = "numkit_py", frozen)]
pub(crate) struct PyScaled(Scaled128);

/// Only accept fixed-point operands and integers representable at scale zero.
fn operand(value: &Bound<'_, PyAny>) -> PyResult<Option<Scaled128>> {
    if let Ok(x) = value.cast::<PyScaled>() {
        Ok(Some(x.get().0))
    } else if value.is_instance_of::<PyInt>() {
        Ok(Some(Scaled128::new(value.extract()?, 0)))
    } else {
        Ok(None)
    }
}

fn require(value: &Bound<'_, PyAny>) -> PyResult<Scaled128> {
    operand(value)?.ok_or_else(|| PyTypeError::new_err("expected Scaled128 or an integer"))
}

/// Keep sticky flags and trap priority in PyContext. An untrapped failure
/// still needs a Python exception because the type has no NaN or infinity.
fn compute(
    py: Python<'_>,
    context: Option<Bound<'_, PyContext>>,
    zero_numerator: bool,
    op: impl FnOnce(Rounding) -> Result<(Scaled128, Status), ConversionError> + Send,
) -> PyResult<PyScaled> {
    let result = current::or_current(py, context)?
        .get()
        .compute(py, 39, |cx| match op(cx.rounding) {
            Ok((value, status)) => {
                cx.raise(status);
                Ok(value)
            }
            Err(e) => {
                cx.raise(match e {
                    ConversionError::Range => Status::OVERFLOW,
                    ConversionError::Inexact => Status::INEXACT,
                    ConversionError::DivisionByZero if !zero_numerator => Status::DIVISION_BY_ZERO,
                    _ => Status::INVALID_OPERATION,
                });
                Err(e)
            }
        })?;
    result.map(PyScaled).map_err(|e| match e {
        ConversionError::Range => PyOverflowError::new_err("Scaled128 out of range"),
        ConversionError::Inexact => PyArithmeticError::new_err("inexact Scaled128 result"),
        ConversionError::DivisionByZero if !zero_numerator => {
            PyZeroDivisionError::new_err("division by zero")
        }
        ConversionError::DivisionByZero => PyValueError::new_err("undefined zero divided by zero"),
        _ => PyValueError::new_err(e.to_string()),
    })
}

enum Operation {
    Add,
    Subtract,
    Multiply,
    Divide,
}

fn binary(
    lhs: Scaled128,
    other: &Bound<'_, PyAny>,
    reflected: bool,
    op: Operation,
) -> PyResult<Py<PyAny>> {
    let Some(rhs) = operand(other)? else {
        return operand::unsupported(other);
    };
    let (x, y) = if reflected { (rhs, lhs) } else { (lhs, rhs) };
    let py = other.py();
    compute(py, None, x.is_zero(), |mode| {
        let z = match op {
            Operation::Multiply => return x.checked_mul_with_status(y, mode),
            Operation::Divide => return x.checked_div_with_status(y, mode),
            Operation::Add => x.checked_add(y)?,
            Operation::Subtract => x.checked_sub(y)?,
        };
        // Exact sums prefer the finer input scale. They may still drop
        // trailing zeros to fit without changing the numerical value.
        let flags = if !z.is_zero() && z.scale() < x.scale().max(y.scale()) {
            Status::ROUNDED
        } else {
            Status::EMPTY
        };
        Ok((z, flags))
    })?
    .into_py_any(py)
}

#[pymethods]
impl PyScaled {
    #[new]
    #[pyo3(signature = (coefficient, scale=0))]
    fn new(coefficient: i128, scale: i32) -> Self {
        Self(Scaled128::new(coefficient, scale))
    }

    #[getter]
    fn coefficient(&self) -> i128 {
        self.0.coefficient()
    }

    #[getter]
    fn scale(&self) -> i32 {
        self.0.scale()
    }

    /// Import a finite decimal.Decimal with its exact scale. Negative zero
    /// becomes positive zero because the coefficient is a signed integer.
    #[staticmethod]
    fn from_decimal(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        DECIMAL.require(value)?;
        let x = decimal::import(value)?;
        if !x.is_finite() {
            return Err(PyValueError::new_err("expected a finite decimal"));
        }
        // TryFrom may shed trailing zeros to fit. The Python interchange
        // method requires the original coefficient and scale to fit as-is.
        if x.precision() <= 39
            && i32::try_from(x.scale()).is_ok()
            && let Ok(z) = Scaled128::try_from(&x)
            && i64::from(z.scale()) == x.scale()
        {
            return Ok(Self(z));
        }
        Err(PyOverflowError::new_err(
            "decimal parts exceed Scaled128 range",
        ))
    }

    /// Return a decimal.Decimal with the stored scale, without rounding.
    fn to_decimal<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyDecimal(self.0.into()).to_decimal(py)
    }

    /// Round to a signed scale using an explicit or current numkit context.
    #[pyo3(signature = (scale, context=None))]
    fn rescale(
        &self,
        py: Python<'_>,
        scale: i32,
        context: Option<Bound<'_, PyContext>>,
    ) -> PyResult<Self> {
        compute(py, context, false, |mode| {
            self.0.rescale_with_status(scale, mode)
        })
    }

    /// Round a quotient once at the requested scale.
    #[pyo3(signature = (divisor, scale, context=None))]
    fn div_to(
        &self,
        divisor: &Bound<'_, PyAny>,
        scale: i32,
        context: Option<Bound<'_, PyContext>>,
    ) -> PyResult<Self> {
        let d = require(divisor)?;
        compute(divisor.py(), context, self.0.is_zero(), |mode| {
            self.0.checked_div_to_with_status(d, scale, mode)
        })
    }

    /// Round self times factor divided by divisor once at the requested scale.
    #[pyo3(signature = (factor, divisor, scale, context=None))]
    fn mul_div_to(
        &self,
        factor: &Bound<'_, PyAny>,
        divisor: &Bound<'_, PyAny>,
        scale: i32,
        context: Option<Bound<'_, PyContext>>,
    ) -> PyResult<Self> {
        let (b, d) = (require(factor)?, require(divisor)?);
        compute(
            divisor.py(),
            context,
            self.0.is_zero() || b.is_zero(),
            |mode| self.0.checked_mul_div_to_with_status(b, d, scale, mode),
        )
    }

    fn __add__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, false, Operation::Add)
    }

    fn __radd__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.__add__(other)
    }

    fn __sub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, false, Operation::Subtract)
    }

    fn __rsub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, true, Operation::Subtract)
    }

    fn __mul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, false, Operation::Multiply)
    }

    fn __rmul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.__mul__(other)
    }

    fn __truediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, false, Operation::Divide)
    }

    fn __rtruediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(self.0, other, true, Operation::Divide)
    }

    fn __pos__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __neg__(&self, py: Python<'_>) -> PyResult<Self> {
        compute(py, None, false, |_| {
            Ok((self.0.checked_neg()?, Status::EMPTY))
        })
    }

    fn __abs__(&self, py: Python<'_>) -> PyResult<Self> {
        compute(py, None, false, |_| {
            Ok((self.0.checked_abs()?, Status::EMPTY))
        })
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<Py<PyAny>> {
        let py = other.py();
        if let Ok(x) = other.cast::<Self>() {
            return op.matches(self.0.cmp(&x.get().0)).into_py_any(py);
        }
        // Comparison accepts even integers too large to be arithmetic
        // operands. Neither side expands a power of ten.
        if other.is_instance_of::<PyInt>() {
            return self
                .to_decimal(py)?
                .rich_compare(other, op)
                .map(Bound::unbind);
        }
        operand::unsupported(other)
    }

    fn __hash__(&self, py: Python<'_>) -> PyResult<isize> {
        integer::hash_decimal(py, &self.0.into())
    }

    fn __bool__(&self) -> bool {
        !self.0.is_zero()
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        PyDecimal(self.0.into()).__str__(py)
    }

    fn __repr__(&self) -> String {
        format!(
            "numkit_py.Scaled128({}, {})",
            self.coefficient(),
            self.scale()
        )
    }

    fn __copy__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __deepcopy__(slf: Py<Self>, _memo: &Bound<'_, PyAny>) -> Py<Self> {
        slf
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> (Bound<'py, PyType>, (i128, i32)) {
        (slf.get_type(), (slf.get().coefficient(), slf.get().scale()))
    }
}
