//! Arbitrary-precision decimals with the operators of decimal.Decimal.
use std::borrow::Cow;

use numkit::{Context, Decimal, DecimalUint, MAX_PRECISION, Rounding};
use pyo3::{
    Bound, IntoPyObject, IntoPyObjectExt, Py, PyAny, PyResult, Python,
    basic::CompareOp,
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    pyclass, pymethods,
    types::{PyAnyMethods, PyInt, PyTuple},
};

use crate::{
    Class, DECIMAL,
    context::PyContext,
    current, integer,
    operand::{self, Number},
    rational::PyRational,
};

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

/// Run an operator in the current context.
fn binary(
    a: &Decimal,
    b: &Bound<'_, PyAny>,
    reflected: bool,
    op: impl FnOnce(&mut Context, &Decimal, &Decimal) -> Decimal + Send,
) -> PyResult<Py<PyAny>> {
    let py = b.py();
    let Some(b) = operand::decimal(b)? else {
        return operand::unsupported(b);
    };
    let digits = a.precision().max(b.precision());
    let (x, y) = if reflected { (&*b, a) } else { (a, &*b) };
    let value = current::get(py)?
        .get()
        .compute(py, digits, |cx| op(cx, x, y))?;
    PyDecimal(value).into_py_any(py)
}

/// Apply the exponent limits to an integer quotient. Its exponent of zero
/// can be too large for a clamped context. Python skips infinite divisors.
fn limit(cx: &mut Context, q: Decimal, y: &Decimal) -> Decimal {
    if y.is_infinite() { q } else { cx.round(&q) }
}

/// Truncate a quotient to an integer.
pub(crate) fn quotient(cx: &mut Context, x: &Decimal, y: &Decimal) -> Decimal {
    let q = cx.div_int(x, y);
    limit(cx, q, y)
}

/// Compute the same quotient together with its remainder.
pub(crate) fn div_rem(cx: &mut Context, x: &Decimal, y: &Decimal) -> (Decimal, Decimal) {
    let (q, r) = cx.div_rem(x, y);
    (limit(cx, q, y), r)
}

/// Take a logarithm. Like Python, apply the exponent limits to an exact zero.
pub(crate) fn log10(cx: &mut Context, x: &Decimal) -> Decimal {
    let z = cx.log10(x);
    cx.round(&z)
}

/// Compute the integer quotient and remainder in the current context.
fn divmod(a: &Decimal, b: &Bound<'_, PyAny>, reflected: bool) -> PyResult<Py<PyAny>> {
    let py = b.py();
    let Some(b) = operand::decimal(b)? else {
        return operand::unsupported(b);
    };
    let digits = a.precision().max(b.precision());
    let (x, y) = if reflected { (&*b, a) } else { (a, &*b) };
    let (q, r) = current::get(py)?
        .get()
        .compute(py, digits, |cx| div_rem(cx, x, y))?;
    (PyDecimal(q), PyDecimal(r)).into_py_any(py)
}

/// Round to a Python integer independently of any context. Bound the
/// expansion of a positive exponent.
fn integral<'py>(py: Python<'py>, x: &Decimal, mode: Rounding) -> PyResult<Bound<'py, PyAny>> {
    if x.is_nan() {
        return Err(PyValueError::new_err("cannot convert NaN to integer"));
    }
    if x.is_infinite() {
        return Err(PyOverflowError::new_err(
            "cannot convert Infinity to integer",
        ));
    }
    let n = Context::DEFAULT
        .with_rounding(mode)
        .integral_value(x)
        .to_bigint()
        .map_err(|_| PyOverflowError::new_err("integer exceeds 10,000,000 digits"))?;
    integer::export(py, &n)
}

#[pymethods]
impl PyDecimal {
    #[new]
    fn new(value: &Bound<'_, PyAny>) -> PyResult<Self> {
        DECIMAL.require(value)?;
        import(value).map(Self)
    }

    /// Return a decimal.Decimal without applying the ambient context.
    pub(crate) fn to_decimal<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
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

    /// Return the square root, rounded half to even.
    #[pyo3(signature = (context=None))]
    fn sqrt(&self, py: Python<'_>, context: Option<Bound<'_, PyContext>>) -> PyResult<Self> {
        self.unary(py, current::or_current(py, context)?.get(), |cx, x| {
            cx.sqrt(x)
        })
    }

    /// Return the natural exponential, rounded half to even.
    #[pyo3(signature = (context=None))]
    fn exp(&self, py: Python<'_>, context: Option<Bound<'_, PyContext>>) -> PyResult<Self> {
        self.unary(py, current::or_current(py, context)?.get(), |cx, x| {
            cx.exp(x)
        })
    }

    /// Return the natural logarithm, rounded half to even.
    #[pyo3(signature = (context=None))]
    fn ln(&self, py: Python<'_>, context: Option<Bound<'_, PyContext>>) -> PyResult<Self> {
        self.unary(py, current::or_current(py, context)?.get(), |cx, x| {
            cx.ln(x)
        })
    }

    /// Return the base-ten logarithm, rounded half to even.
    #[pyo3(signature = (context=None))]
    fn log10(&self, py: Python<'_>, context: Option<Bound<'_, PyContext>>) -> PyResult<Self> {
        self.unary(py, current::or_current(py, context)?.get(), log10)
    }

    /// Compute self * other + third with one rounding.
    #[pyo3(signature = (other, third, context=None))]
    fn fma(
        slf: &Bound<'_, Self>,
        other: &Bound<'_, PyAny>,
        third: &Bound<'_, PyAny>,
        context: Option<Bound<'_, PyContext>>,
    ) -> PyResult<Self> {
        current::or_current(slf.py(), context)?
            .get()
            .fma(slf.as_any(), other, third)
    }

    fn __add__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, |cx, x, y| cx.add(x, y))
    }

    fn __radd__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, |cx, x, y| cx.add(x, y))
    }

    fn __sub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, |cx, x, y| cx.sub(x, y))
    }

    fn __rsub__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, |cx, x, y| cx.sub(x, y))
    }

    fn __mul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, |cx, x, y| cx.mul(x, y))
    }

    fn __rmul__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, |cx, x, y| cx.mul(x, y))
    }

    fn __truediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, |cx, x, y| cx.div(x, y))
    }

    fn __rtruediv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, |cx, x, y| cx.div(x, y))
    }

    fn __floordiv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, quotient)
    }

    fn __rfloordiv__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, quotient)
    }

    fn __mod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, false, |cx, x, y| cx.rem(x, y))
    }

    fn __rmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        binary(&self.0, other, true, |cx, x, y| cx.rem(x, y))
    }

    /// Raise to a power. A modulus is not supported.
    fn __pow__(
        &self,
        other: &Bound<'_, PyAny>,
        modulo: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        if modulo.is_some() {
            return operand::unsupported(other);
        }
        binary(&self.0, other, false, |cx, x, y| cx.pow(x, y))
    }

    fn __rpow__(
        &self,
        other: &Bound<'_, PyAny>,
        modulo: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        if modulo.is_some() {
            return operand::unsupported(other);
        }
        binary(&self.0, other, true, |cx, x, y| cx.pow(x, y))
    }

    fn __divmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        divmod(&self.0, other, false)
    }

    fn __rdivmod__(&self, other: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        divmod(&self.0, other, true)
    }

    fn __pos__(&self, py: Python<'_>) -> PyResult<Self> {
        self.unary(py, current::get(py)?.get(), Context::plus)
    }

    fn __neg__(&self, py: Python<'_>) -> PyResult<Self> {
        self.unary(py, current::get(py)?.get(), Context::minus)
    }

    fn __abs__(&self, py: Python<'_>) -> PyResult<Self> {
        self.unary(py, current::get(py)?.get(), Context::abs)
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<Py<PyAny>> {
        operand::richcmp(Number::Decimal(Cow::Borrowed(&self.0)), other, op)
    }

    fn __hash__(slf: &Bound<'_, Self>) -> PyResult<isize> {
        let x = &slf.get().0;
        if x.is_signaling() {
            return Err(PyTypeError::new_err("cannot hash a signaling NaN"));
        }
        if x.is_nan() {
            // NaNs differ from each other, so hash their identity.
            return slf
                .py()
                .get_type::<PyAny>()
                .call_method1("__hash__", (slf,))?
                .extract();
        }
        integer::hash_decimal(slf.py(), x)
    }

    fn __bool__(&self) -> bool {
        !self.0.is_zero()
    }

    fn __int__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integral(py, &self.0, Rounding::Down)
    }

    fn __trunc__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integral(py, &self.0, Rounding::Down)
    }

    fn __floor__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integral(py, &self.0, Rounding::Floor)
    }

    fn __ceil__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        integral(py, &self.0, Rounding::Ceiling)
    }

    /// Round half to even to an integer, or round to a number of places
    /// with the rounding mode of the current context.
    #[pyo3(signature = (ndigits=None))]
    fn __round__(&self, py: Python<'_>, ndigits: Option<i64>) -> PyResult<Py<PyAny>> {
        let Some(places) = ndigits else {
            return integral(py, &self.0, Rounding::HalfEven).map(Bound::unbind);
        };
        self.unary(py, current::get(py)?.get(), |cx, x| cx.quantize(x, places))?
            .into_py_any(py)
    }

    /// Round to the nearest binary64 value.
    fn __float__(&self) -> PyResult<f64> {
        if self.0.is_signaling() {
            return Err(PyValueError::new_err(
                "cannot convert signaling NaN to float",
            ));
        }
        Ok(self.0.to_f64().value())
    }

    pub(crate) fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let mut s = self.0.to_string();
        if !current::get(py)?.get().capitals() {
            s = s.replace('E', "e");
        }
        Ok(s)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Class::wrap(&self.to_decimal(py)?, "Decimal")
    }

    fn __copy__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __deepcopy__(slf: Py<Self>, _memo: &Bound<'_, PyAny>) -> Py<Self> {
        slf
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<impl IntoPyObject<'py>> {
        Ok((slf.get_type(), (slf.get().to_decimal(slf.py())?,)))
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
