//! Arbitrary-precision decimals.
use numkit::{Context, Decimal, DecimalUint, MAX_PRECISION};
use pyo3::{
    Bound, PyAny, PyResult, Python,
    exceptions::{PyOverflowError, PyValueError},
    pyclass, pymethods,
    types::{PyAnyMethods, PyInt, PyTuple},
};

use crate::{DECIMAL, context::PyContext, rational::PyRational};

/// An exact numkit decimal, constructed from decimal.Decimal.
#[pyclass(name = "Decimal", frozen, module = "numkit_py")]
pub(crate) struct PyDecimal(pub(crate) Decimal);

/// Decimal digits in each stored coefficient word.
const DIGITS: usize = DecimalUint::RADIX.ilog10() as usize;

/// Read sign, digits and exponent without rounding.
pub(crate) fn import(value: &Bound<'_, PyAny>) -> PyResult<Decimal> {
    let parts = value.call_method0("as_tuple")?;
    let negative = match parts.getattr("sign")?.extract::<u8>()? {
        0 => false,
        1 => true,
        _ => return Err(PyValueError::new_err("invalid decimal sign")),
    };
    let digits = parts.getattr("digits")?;
    if digits.len()? > MAX_PRECISION {
        return Err(PyOverflowError::new_err("too many decimal digits"));
    }
    let digits = digits.extract::<Vec<u8>>()?;
    if digits.iter().any(|&d| d > 9) {
        return Err(PyValueError::new_err("invalid decimal digit"));
    }
    let exp = parts.getattr("exponent")?;
    if exp.is_instance_of::<PyInt>() {
        // Pack the digits directly into the stored decimal words.
        let words: Vec<u64> = digits
            .rchunks(DIGITS)
            .map(|x| x.iter().fold(0, |n, &d| n * 10 + u64::from(d)))
            .collect();
        return Decimal::from_decimal_limbs(negative, &words, exp.extract()?)
            .map_err(|e| PyOverflowError::new_err(e.to_string()));
    }
    // The public Parts codec only has a single, payload-free NaN.
    let mut literal = match exp.extract::<String>()?.as_str() {
        "F" => return Ok(Decimal::INFINITY.with_sign(negative)),
        "n" => String::from("NaN"),
        "N" => String::from("sNaN"),
        _ => return Err(PyValueError::new_err("invalid decimal form")),
    };
    literal.extend(digits.into_iter().map(|d| char::from(b'0' + d)));
    let x = literal
        .parse::<Decimal>()
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(x.with_sign(negative))
}

#[pymethods]
impl PyDecimal {
    #[new]
    fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        DECIMAL.require(value)?;
        import(value).map(Self)
    }

    /// Return a decimal.Decimal without applying the ambient context.
    fn to_decimal<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let decimal = DECIMAL.get(py)?;
        let sign = u8::from(self.0.is_sign_negative());
        let limbs = self.0.coefficient_limbs();
        let mut digits = Vec::with_capacity(self.0.precision() + DIGITS);
        for &word in limbs.as_slice().iter().rev() {
            let digit = |i| (word / 10u64.pow(i) % 10) as u8;
            digits.extend((0..DIGITS as u32).rev().map(digit));
        }
        let zeros = digits.iter().take_while(|&&d| d == 0).count();
        let mut digits = digits.split_off(zeros);
        if digits.is_empty() && !self.0.is_nan() {
            digits.push(0);
        }
        let digits = PyTuple::new(py, digits)?;
        if self.0.is_finite() {
            return decimal.call1(((sign, digits, self.0.exponent()),));
        }
        let marker = if self.0.is_infinite() {
            "F"
        } else if self.0.is_signaling() {
            "N"
        } else {
            "n"
        };
        decimal.call1(((sign, digits, marker),))
    }

    /// Convert a finite value exactly, losing the decimal scale and any zero sign.
    fn to_rational(&self) -> PyResult<PyRational> {
        self.0
            .to_rational()
            .map(PyRational)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Round once using the supplied numkit context.
    fn round(&self, py: Python<'_>, context: &PyContext) -> PyResult<Self> {
        self.unary(py, context, |cx, x| cx.round(x))
    }
}

impl PyDecimal {
    /// Compute with this value in the given context.
    fn unary(
        &self,
        py: Python<'_>,
        context: &PyContext,
        op: impl FnOnce(&mut Context, &Decimal) -> Decimal + Send,
    ) -> PyResult<Self> {
        context
            .compute(py, self.0.precision(), |cx| op(cx, &self.0))
            .map(Self)
    }
}
