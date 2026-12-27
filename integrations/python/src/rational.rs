//! Exact fractions with the operators of fractions.Fraction.
use std::borrow::Cow;

use numkit::{BigInt, BigUint, ConversionError, Rational, Rounding};
use pyo3::{
    Bound, IntoPyObject, IntoPyObjectExt, Py, PyAny, PyErr, PyResult, Python,
    basic::CompareOp,
    exceptions::{PyOverflowError, PyValueError, PyZeroDivisionError},
    pyclass, pyfunction, pymethods,
    types::PyAnyMethods,
};

use crate::{
    Class, FRACTION,
    context::PyContext,
    decimal::PyDecimal,
    integer,
    operand::{self, Number},
};

/// Release the GIL for operands with this many 64-bit words in total.
const DETACH: usize = 64;

/// An exact numkit rational, constructed from fractions.Fraction.
#[pyclass(name = "Rational", frozen, module = "numkit_py")]
pub(crate) struct PyRational(pub(crate) Rational);

/// Map a failed operation to the exception that Fraction raises.
fn failure(e: ConversionError) -> PyErr {
    match e {
        ConversionError::DivisionByZero => PyZeroDivisionError::new_err("division by zero"),
        ConversionError::Range => {
            PyOverflowError::new_err("the result can exceed 10,000,000 digits")
        }
        e => PyValueError::new_err(e.to_string()),
    }
}

/// Reduce integer components to lowest terms.
pub(crate) fn ratio(numerator: BigInt, denominator: BigUint) -> PyResult<Rational> {
    Rational::from_ratio(numerator, denominator).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Restore a pickled fraction from its integer components.
#[pyfunction]
#[pyo3(name = "_rational")]
pub(crate) fn restore(
    numerator: &Bound<'_, PyAny>,
    denominator: &Bound<'_, PyAny>,
) -> PyResult<PyRational> {
    components(numerator, denominator).map(PyRational)
}

/// Read a signed numerator and a positive denominator. Another class can
/// use integers that are not of type int.
fn components(numerator: &Bound<'_, PyAny>, denominator: &Bound<'_, PyAny>) -> PyResult<Rational> {
    let index = numerator.py().import("operator")?.getattr("index")?;
    let denominator = index.call1((denominator,))?;
    if denominator.le(0)? {
        return Err(PyValueError::new_err("the denominator must be positive"));
    }
    let numerator = integer::import(&index.call1((numerator,))?)?;
    ratio(numerator, integer::magnitude(&denominator)?)
}

/// Read the integer components of any numbers.Rational.
pub(crate) fn import(value: &Bound<'_, PyAny>) -> PyResult<Rational> {
    components(&value.getattr("numerator")?, &value.getattr("denominator")?)
}

/// Total words in both components.
fn words(x: &Rational) -> usize {
    x.numerator_limbs().len() + x.denominator_limbs().len()
}

/// Run an exact operation, releasing the GIL if it can take long.
fn run<T: Send>(py: Python<'_>, size: usize, op: impl FnOnce() -> T + Send) -> T {
    if size >= DETACH { py.detach(op) } else { op() }
}

/// Order the operands of an operator and compute exactly.
fn binary<T: Send>(
    a: &Rational,
    b: &Bound<'_, PyAny>,
    reflected: bool,
    op: impl FnOnce(&Rational, &Rational) -> Result<T, ConversionError> + Send,
) -> PyResult<Option<T>> {
    let Some(rhs) = operand::rational(b)? else {
        return Ok(None);
    };
    let (x, y) = if reflected { (&*rhs, a) } else { (a, &*rhs) };
    run(b.py(), words(x) + words(y), || op(x, y))
        .map(Some)
        .map_err(failure)
}

/// Apply an operator with a rational result.
fn arithmetic(
    a: &Rational,
    b: &Bound<'_, PyAny>,
    reflected: bool,
    op: impl FnOnce(&Rational, &Rational) -> Result<Rational, ConversionError> + Send,
) -> PyResult<Py<PyAny>> {
    match binary(a, b, reflected, op)? {
        Some(x) => PyRational(x).into_py_any(b.py()),
        None => operand::unsupported(b),
    }
}

/// Floor division and the remainder with the sign of the divisor.
fn div_mod(x: &Rational, y: &Rational) -> Result<(Rational, Rational), ConversionError> {
    let q = x.checked_div(y)?.floor();
    let r = x - &(y * &q);
    Ok((q, r))
}

/// Raise to an integer. Zero and the two units accept any exponent.
fn power(x: &Rational, n: &Rational) -> Result<Rational, ConversionError> {
    if !n.is_integer() {
        return Err(ConversionError::Invalid);
    }
    let n = n.numerator();
    if let Ok(k) = i32::try_from(&n) {
        return x.checked_powi(k);
    }
    let odd = n.magnitude().bit(0);
    if *x == Rational::ZERO {
        // This exponent is not zero, so only its sign matters.
        return x.checked_powi(if n < BigInt::ZERO { -1 } else { 1 });
    }
    if *x == Rational::ONE || (*x == -Rational::ONE && !odd) {
        return Ok(Rational::ONE);
    }
    if *x == -Rational::ONE {
        return Ok(-Rational::ONE);
    }
    Err(ConversionError::Range)
}

/// Raise to a power, or explain why the exponent is not supported.
fn pow(
    a: &Rational,
    b: &Bound<'_, PyAny>,
    modulo: Option<&Bound<'_, PyAny>>,
    reflected: bool,
) -> PyResult<Py<PyAny>> {
    if modulo.is_some() {
        return operand::unsupported(b);
    }
    let Some(rhs) = operand::rational(b)? else {
        return operand::unsupported(b);
    };
    let (x, n) = if reflected { (&*rhs, a) } else { (a, &*rhs) };
    if !n.is_integer() {
        return Err(PyValueError::new_err(
            "a rational power requires an integer exponent",
        ));
    }
    // The size of the result is not known, so release the GIL for any
    // exponent of more than a few bits.
    let size = if n.numerator().bits() > 8 {
        DETACH
    } else {
        words(x)
    };
    let z = run(b.py(), size, || power(x, n)).map_err(failure)?;
    PyRational(z).into_py_any(b.py())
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

    /// This value, for numbers.Rational.
    #[getter]
    fn real(slf: Py<Self>) -> Py<Self> {
        slf
    }

    /// Zero, for numbers.Rational.
    #[getter]
    fn imag(&self) -> u8 {
        0
    }

    /// This value, for numbers.Rational.
    fn conjugate(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __add__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, false, |x, y| Ok(x + y))
    }

    fn __radd__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, true, |x, y| Ok(x + y))
    }

    fn __sub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, false, |x, y| Ok(x - y))
    }

    fn __rsub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, true, |x, y| Ok(x - y))
    }

    fn __mul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, false, |x, y| Ok(x * y))
    }

    fn __rmul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, true, |x, y| Ok(x * y))
    }

    fn __truediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, false, Rational::checked_div)
    }

    fn __rtruediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, true, Rational::checked_div)
    }

    fn __mod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, false, |x, y| Ok(div_mod(x, y)?.1))
    }

    fn __rmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        arithmetic(&self.0, other, true, |x, y| Ok(div_mod(x, y)?.1))
    }

    fn __floordiv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.floor_div(other, false)
    }

    fn __rfloordiv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.floor_div(other, true)
    }

    fn __divmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.divmod(other, false)
    }

    fn __rdivmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        self.divmod(other, true)
    }

    /// Raise to an integer power. A modulus is not supported.
    fn __pow__(
        &self,
        other: &Bound<'_, PyAny>,
        modulo: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        pow(&self.0, other, modulo, false)
    }

    fn __rpow__(
        &self,
        other: &Bound<'_, PyAny>,
        modulo: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        pow(&self.0, other, modulo, true)
    }

    fn __pos__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __neg__(&self) -> Self {
        Self(-&self.0)
    }

    fn __abs__(&self) -> Self {
        Self(if self.0.is_sign_negative() {
            -&self.0
        } else {
            self.0.clone()
        })
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<Py<PyAny>> {
        operand::richcmp(Number::Rational(Cow::Borrowed(&self.0)), other, op)
    }

    fn __hash__(&self, py: Python<'_>) -> PyResult<isize> {
        integer::hash_rational(py, &self.0)
    }

    fn __bool__(&self) -> bool {
        self.0 != Rational::ZERO
    }

    fn __int__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.integral(py, Rounding::Down)
    }

    fn __trunc__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.integral(py, Rounding::Down)
    }

    fn __floor__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.integral(py, Rounding::Floor)
    }

    fn __ceil__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.integral(py, Rounding::Ceiling)
    }

    /// Round half to even to an integer or to a multiple of a power of ten.
    #[pyo3(signature = (ndigits=None))]
    fn __round__(&self, py: Python<'_>, ndigits: Option<i64>) -> PyResult<Py<PyAny>> {
        let Some(places) = ndigits else {
            return self.integral(py, Rounding::HalfEven).map(Bound::unbind);
        };
        let size = if places.unsigned_abs() > 100 {
            DETACH
        } else {
            words(&self.0)
        };
        let rounded = run(py, size, || {
            let power = places
                .checked_neg()
                .and_then(|n| i32::try_from(n).ok())
                .ok_or(ConversionError::Range)?;
            let unit = Rational::from_integer(10).checked_powi(power)?;
            Ok(&self.0.checked_div(&unit)?.round(Rounding::HalfEven) * &unit)
        });
        rounded.map(Self).map_err(failure)?.into_py_any(py)
    }

    /// Round to the nearest binary64 value.
    fn __float__(&self) -> PyResult<f64> {
        let x = self.0.to_f64().value();
        if x.is_infinite() {
            return Err(PyOverflowError::new_err("fraction too large for a float"));
        }
        Ok(x)
    }

    fn __str__(&self) -> String {
        self.0.to_string()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Class::wrap(&self.to_fraction(py)?, "Rational")
    }

    fn __copy__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __deepcopy__(slf: Py<Self>, _memo: &Bound<'_, PyAny>) -> Py<Self> {
        slf
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<impl IntoPyObject<'py>> {
        // Fraction pickles as decimal text before Python 3.11.
        let py = slf.py();
        let x = slf.get();
        let components = (x.numerator(py)?, x.denominator(py)?);
        Ok((py.import("numkit_py")?.getattr("_rational")?, components))
    }
}

impl PyRational {
    /// Round to a Python integer.
    fn integral<'py>(&self, py: Python<'py>, mode: Rounding) -> PyResult<Bound<'py, PyAny>> {
        integer::export(py, &self.0.round(mode).numerator())
    }

    /// Return the floor of the quotient as a Python integer.
    fn floor_div(&self, other: &Bound<'_, PyAny>, reflected: bool) -> PyResult<Py<PyAny>> {
        let q = binary(&self.0, other, reflected, |x, y| {
            Ok(x.checked_div(y)?.floor().numerator())
        })?;
        match q {
            Some(q) => integer::export(other.py(), &q).map(Bound::unbind),
            None => operand::unsupported(other),
        }
    }

    /// Return the integer quotient and rational remainder.
    fn divmod(&self, other: &Bound<'_, PyAny>, reflected: bool) -> PyResult<Py<PyAny>> {
        let py = other.py();
        match binary(&self.0, other, reflected, div_mod)? {
            Some((q, r)) => (integer::export(py, &q.numerator())?, Self(r)).into_py_any(py),
            None => operand::unsupported(other),
        }
    }
}
