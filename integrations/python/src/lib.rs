//! Exact Python interchange for numkit fractions, decimals and contexts.
use numkit::{BigInt, BigUint, Decimal, MAX_PRECISION, Rational};
use pyo3::{
    Bound, PyAny, PyResult, Python,
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    pyclass, pymethods, pymodule,
    types::{PyAnyMethods, PyBytes, PyInt, PyModule, PyModuleMethods, PyTuple},
};

mod context;
use context::PyContext;

#[pymodule]
fn numkit_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyDecimal>()?;
    m.add_class::<PyRational>()?;
    m.add_class::<PyContext>()
}

fn require(value: &Bound<'_, PyAny>, module: &str, name: &str) -> PyResult<()> {
    let class = value.py().import(module)?.getattr(name)?;
    if !value.is_instance(&class)? {
        return Err(PyTypeError::new_err(format!("expected {module}.{name}")));
    }
    Ok(())
}

// Use Python's arbitrary-size integer protocol. Decimal text conversions
// are subject to the interpreter's integer-string digit limit.
fn magnitude(value: &Bound<'_, PyAny>) -> PyResult<BigUint> {
    let bits: usize = value.call_method0("bit_length")?.extract()?;
    let bytes = value.call_method1("to_bytes", (bits.div_ceil(8), "little"))?;
    Ok(BigUint::from_bytes_le(bytes.extract()?))
}

fn integer<'py>(py: Python<'py>, x: &BigUint) -> PyResult<Bound<'py, PyAny>> {
    let bytes = PyBytes::new(py, &x.to_bytes_le());
    py.get_type::<PyInt>()
        .call_method1("from_bytes", (bytes, "little"))
}

/// An exact numkit rational, constructed from fractions.Fraction.
#[pyclass(name = "Rational", frozen, module = "numkit_py")]
struct PyRational(Rational);

#[pymethods]
impl PyRational {
    #[new]
    fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        require(value, "fractions", "Fraction")?;
        let n = value.getattr("numerator")?;
        let abs = BigInt::from(magnitude(&n.abs()?)?);
        let numerator = if n.lt(0)? { -abs } else { abs };
        let denominator = magnitude(&value.getattr("denominator")?)?;
        Rational::from_ratio(numerator, denominator)
            .map(Self)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Return a fractions.Fraction with the exact integer components.
    fn to_fraction<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let n = self.0.numerator();
        let abs = integer(py, n.magnitude())?;
        let numerator = if n < BigInt::ZERO { abs.neg()? } else { abs };
        let denominator = integer(py, &self.0.denominator())?;
        py.import("fractions")?
            .getattr("Fraction")?
            .call1((numerator, denominator))
    }

    /// Divide once using the supplied numkit context and return a numkit Decimal.
    fn to_decimal(&self, py: Python<'_>, context: &mut PyContext) -> PyResult<PyDecimal> {
        context.compute(py, |cx| self.0.to_decimal(cx))
    }
}

/// An exact numkit decimal, constructed from decimal.Decimal.
#[pyclass(name = "Decimal", frozen, module = "numkit_py")]
struct PyDecimal(Decimal);

#[pymethods]
impl PyDecimal {
    #[new]
    fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        require(value, "decimal", "Decimal")?;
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
            let coeff = BigUint::from_radix_be(&digits, 10)
                .ok_or_else(|| PyValueError::new_err("invalid coefficient"))?;
            return Decimal::from_parts(negative, coeff, exp.extract()?)
                .map(Self)
                .map_err(|e| PyOverflowError::new_err(e.to_string()));
        }
        // The public Parts codec only has a single, payload-free NaN.
        let mut literal = match exp.extract::<String>()?.as_str() {
            "F" => return Ok(Self(Decimal::INFINITY.with_sign(negative))),
            "n" => String::from("NaN"),
            "N" => String::from("sNaN"),
            _ => return Err(PyValueError::new_err("invalid decimal form")),
        };
        literal.extend(digits.into_iter().map(|d| char::from(b'0' + d)));
        let x = literal
            .parse::<Decimal>()
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(Self(x.with_sign(negative)))
    }

    /// Return a decimal.Decimal without applying the ambient context.
    fn to_decimal<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let decimal = py.import("decimal")?.getattr("Decimal")?;
        let sign = u8::from(self.0.is_sign_negative());
        let payload = self.0.coefficient();
        let digits = if self.0.is_nan() && payload == BigUint::ZERO {
            PyTuple::empty(py)
        } else {
            PyTuple::new(py, payload.to_radix_be(10))?
        };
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
    fn round(&self, py: Python<'_>, context: &mut PyContext) -> PyResult<Self> {
        context.compute(py, |cx| cx.round(&self.0))
    }
}
