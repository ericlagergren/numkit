//! Conversions of operands and comparisons between Python numbers.
use std::{borrow::Cow, cmp::Ordering};

use numkit::{BigUint, Context, Decimal, Rational, Status};
use pyo3::{
    Bound, Py, PyAny, PyResult,
    basic::CompareOp,
    exceptions::{PyOverflowError, PyTypeError},
    types::{PyAnyMethods, PyBool, PyComplex, PyComplexMethods, PyFloat, PyFloatMethods, PyInt},
};

use crate::{
    DECIMAL, FRACTION, RATIONAL, current,
    decimal::{self, PyDecimal},
    integer,
    rational::{self, PyRational},
};

/// Return NotImplemented, so that Python tries the reflected method and
/// finally raises TypeError.
pub(crate) fn unsupported(value: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    Ok(value.py().NotImplemented())
}

/// Read a decimal arithmetic operand exactly. Like decimal.Decimal, accept
/// integers but not floats or fractions.
pub(crate) fn decimal<'a>(value: &'a Bound<'_, PyAny>) -> PyResult<Option<Cow<'a, Decimal>>> {
    if let Ok(x) = value.cast::<PyDecimal>() {
        return Ok(Some(Cow::Borrowed(&x.get().0)));
    }
    if value.is_instance_of::<PyInt>() {
        let x = Decimal::from(integer::import(value)?);
        if x.precision() > Context::MAX_PRECISION {
            return Err(PyOverflowError::new_err("too many decimal digits"));
        }
        return Ok(Some(Cow::Owned(x)));
    }
    if DECIMAL.matches(value)? {
        return decimal::import(value).map(|x| Some(Cow::Owned(x)));
    }
    Ok(None)
}

/// Read an argument that must be a decimal operand.
pub(crate) fn require<'a>(value: &'a Bound<'_, PyAny>) -> PyResult<Cow<'a, Decimal>> {
    decimal(value)?.ok_or_else(|| {
        PyTypeError::new_err("expected numkit_py.Decimal, decimal.Decimal or an integer")
    })
}

/// Read a rational arithmetic operand exactly. Like fractions.Fraction,
/// accept integers but not decimals.
pub(crate) fn rational<'a>(value: &'a Bound<'_, PyAny>) -> PyResult<Option<Cow<'a, Rational>>> {
    if let Ok(x) = value.cast::<PyRational>() {
        return Ok(Some(Cow::Borrowed(&x.get().0)));
    }
    if value.is_instance_of::<PyInt>() {
        return rational::ratio(integer::import(value)?, BigUint::from(1u8))
            .map(|x| Some(Cow::Owned(x)));
    }
    if FRACTION.matches(value)? {
        return rational::import(value).map(|x| Some(Cow::Owned(x)));
    }
    Ok(None)
}

/// An exact comparison operand.
pub(crate) enum Number<'a> {
    Decimal(Cow<'a, Decimal>),
    Rational(Cow<'a, Rational>),
}

impl Number<'_> {
    /// Compare exactly, or return `None` for a NaN. Scaling multiplies by
    /// the denominator, so a large exponent is never expanded.
    fn compare(&self, rhs: &Self) -> Option<Ordering> {
        match (self, rhs) {
            (Self::Decimal(a), Self::Decimal(b)) => a.partial_cmp(b),
            (Self::Rational(a), Self::Rational(b)) => a.partial_cmp(b),
            (Self::Decimal(a), Self::Rational(b)) => mixed(a, b),
            (Self::Rational(a), Self::Decimal(b)) => mixed(b, a).map(Ordering::reverse),
        }
    }

    /// Find a NaN, and whether it signals.
    fn nan(&self) -> Option<bool> {
        match self {
            Self::Decimal(x) if x.is_nan() => Some(x.is_signaling()),
            _ => None,
        }
    }
}

/// Compare a decimal with a fraction over the same denominator.
fn mixed(a: &Decimal, b: &Rational) -> Option<Ordering> {
    let numerator = Decimal::from(b.numerator());
    if !a.is_finite() {
        return a.partial_cmp(&numerator);
    }
    // The product keeps an exponent that is already in range.
    let product = a.coefficient() * b.denominator();
    Decimal::from_parts(a.is_sign_negative(), product, a.exponent())
        .ok()?
        .partial_cmp(&numerator)
}

/// Compare with any Python number. Only a decimal signals: an ordering with
/// a NaN is an invalid operation, as is any use of a signaling NaN. Floats
/// compare by exact value and set FloatOperation.
pub(crate) fn richcmp(
    lhs: Number<'_>,
    other: &Bound<'_, PyAny>,
    op: CompareOp,
) -> PyResult<Py<PyAny>> {
    let py = other.py();
    let equality = matches!(op, CompareOp::Eq | CompareOp::Ne);
    let mut float = None;
    let rhs = if let Ok(x) = other.cast::<PyRational>() {
        Number::Rational(Cow::Borrowed(&x.get().0))
    } else if other.is_instance_of::<PyInt>() {
        Number::Decimal(Cow::Owned(integer::import(other)?.into()))
    } else if let Some(x) = decimal(other)? {
        Number::Decimal(x)
    } else {
        if let Ok(x) = other.cast::<PyFloat>() {
            float = Some(x.value());
        } else if let Ok(z) = other.cast::<PyComplex>()
            && equality
            && z.imag() == 0.0
        {
            float = Some(z.real());
        }
        if let Some(x) = float {
            Number::Decimal(Cow::Owned(x.into()))
        } else if RATIONAL.matches(other)? {
            Number::Rational(Cow::Owned(rational::import(other)?))
        } else {
            return unsupported(other);
        }
    };
    let exact = matches!(lhs, Number::Rational(_)) && float.is_some();
    if float.is_some() && !exact {
        current::get(py)?.get().float_operation(py, !equality)?;
    }
    let ordering = lhs.compare(&rhs);
    if ordering.is_none() && !exact {
        let signaling = lhs.nan() == Some(true) || rhs.nan() == Some(true);
        if signaling || !equality {
            current::get(py)?
                .get()
                .compute(py, 0, |cx| cx.raise(Status::INVALID_OPERATION))?;
        }
    }
    let result = ordering.map_or(matches!(op, CompareOp::Ne), |x| op.matches(x));
    Ok(PyBool::new(py, result).to_owned().into_any().unbind())
}
