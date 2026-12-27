//! Exact fractions.
use numkit::{BigInt, BigUint, Rational};
use pyo3::{
    Bound, PyAny, PyResult, Python, exceptions::PyValueError, pyclass, pymethods,
    types::PyAnyMethods,
};

use crate::{FRACTION, context::PyContext, decimal::PyDecimal, integer};

/// An exact numkit rational, constructed from fractions.Fraction.
#[pyclass(name = "Rational", frozen, module = "numkit_py")]
pub(crate) struct PyRational(pub(crate) Rational);

/// Reduce integer components to lowest terms.
pub(crate) fn ratio(numerator: BigInt, denominator: BigUint) -> PyResult<Rational> {
    Rational::from_ratio(numerator, denominator).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Read a signed numerator and a positive denominator.
fn components(numerator: &Bound<'_, PyAny>, denominator: &Bound<'_, PyAny>) -> PyResult<Rational> {
    if denominator.le(0)? {
        return Err(PyValueError::new_err("the denominator must be positive"));
    }
    ratio(
        integer::import(numerator)?,
        integer::magnitude(denominator)?,
    )
}

/// Read the integer components of any numbers.Rational.
pub(crate) fn import(value: &Bound<'_, PyAny>) -> PyResult<Rational> {
    components(&value.getattr("numerator")?, &value.getattr("denominator")?)
}

/// Total words in both components.
fn words(x: &Rational) -> usize {
    x.numerator_limbs().len() + x.denominator_limbs().len()
}

#[pymethods]
impl PyRational {
    #[new]
    fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        FRACTION.require(value)?;
        import(value).map(Self)
    }

    /// Return a fractions.Fraction with the exact integer components.
    fn to_fraction<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let components = (self.numerator(py)?, self.denominator(py)?);
        FRACTION.get(py)?.call1(components)
    }

    /// Divide once using the supplied numkit context and return a numkit Decimal.
    fn to_decimal(&self, py: Python<'_>, context: &PyContext) -> PyResult<PyDecimal> {
        // A word holds up to 20 digits.
        let digits = words(&self.0).saturating_mul(20);
        context
            .compute(py, digits, |cx| self.0.to_decimal(cx))
            .map(PyDecimal)
    }

    /// Signed numerator in lowest terms.
    #[getter]
    fn numerator<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integer::export(py, &self.0.numerator())
    }

    /// Positive denominator in lowest terms.
    #[getter]
    fn denominator<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integer::export(py, &self.0.denominator().into())
    }
}
