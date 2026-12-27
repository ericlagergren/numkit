//! Map shared Python decimal metadata and signals.
use std::sync::{Mutex, MutexGuard, PoisonError};

use numkit::{Context, Decimal, Rounding, Status};
use pyo3::{
    Bound, IntoPyObject, PyAny, PyErr, PyResult, Python,
    exceptions::{PyOverflowError, PyValueError},
    pyclass, pymethods,
    types::{PyAnyMethods, PyList},
};

use crate::{
    CONTEXT, Class,
    decimal::{PyDecimal, div_rem, log10, quotient},
    operand,
};

/// Release the GIL once the precision or an operand has this many digits.
/// Below it most operations take less time than a switch between threads.
const DETACH: usize = 1000;

const MODES: [(&str, Rounding); 8] = [
    ("ROUND_CEILING", Rounding::Ceiling),
    ("ROUND_FLOOR", Rounding::Floor),
    ("ROUND_UP", Rounding::Up),
    ("ROUND_DOWN", Rounding::Down),
    ("ROUND_HALF_UP", Rounding::HalfUp),
    ("ROUND_HALF_DOWN", Rounding::HalfDown),
    ("ROUND_HALF_EVEN", Rounding::HalfEven),
    ("ROUND_05UP", Rounding::ZeroFiveUp),
];

// In Python trap priority order. Preserve every sticky flag even when
// the operation raises multiple conditions and only one exception.
const SIGNALS: [(&str, Status); 8] = [
    ("InvalidOperation", Status::INVALID_OPERATION),
    ("DivisionByZero", Status::DIVISION_BY_ZERO),
    ("Overflow", Status::OVERFLOW),
    ("Underflow", Status::UNDERFLOW),
    ("Subnormal", Status::SUBNORMAL),
    ("Inexact", Status::INEXACT),
    ("Rounded", Status::ROUNDED),
    ("Clamped", Status::CLAMPED),
];

/// Sticky flags raised so far.
#[derive(Copy, Clone)]
struct Flags {
    status: Status,
    /// Python's FloatOperation has no numkit condition.
    float: bool,
}

/// Independent copy of a decimal.Context with sticky flags and immediate traps.
///
/// The settings never change. A mutex guards the flags, so threads can share
/// a context, and it is never held while Python code or arithmetic runs.
#[pyclass(name = "Context", frozen, module = "numkit_py")]
pub(crate) struct PyContext {
    /// Settings and traps, with no flags.
    inner: Context,
    rounding: &'static str,
    capitals: u8,
    clamp: u8,
    float_trap: bool,
    flags: Mutex<Flags>,
}

#[pymethods]
impl PyContext {
    #[new]
    pub(crate) fn new(source: &Bound<'_, PyAny>) -> PyResult<Self> {
        CONTEXT.require(source)?;
        let mode = source.getattr("rounding")?.extract::<String>()?;
        let &(rounding, value) = MODES
            .iter()
            .find(|(name, _)| *name == mode)
            .ok_or_else(|| PyValueError::new_err("unsupported decimal rounding"))?;
        let clamp = source.getattr("clamp")?.extract()?;
        let emin = source.getattr("Emin")?.extract()?;
        let emax = source.getattr("Emax")?.extract()?;
        let mut inner = Context::new(source.getattr("prec")?.extract()?)
            .and_then(|cx| cx.with_exponents(emin, emax))
            .map_err(|e| PyValueError::new_err(e.to_string()))?
            .with_traps(Status::EMPTY)
            .with_clamp(clamp != 0)
            .with_rounding(value);
        let decimal = source.py().import("decimal")?;
        let flags = source.getattr("flags")?;
        let traps = source.getattr("traps")?;
        let mut status = Status::EMPTY;
        for (name, bit) in SIGNALS {
            let signal = decimal.getattr(name)?;
            if flags.get_item(&signal)?.is_truthy()? {
                status |= bit;
            }
            if traps.get_item(&signal)?.is_truthy()? {
                inner.traps |= bit;
            }
        }
        let float = decimal.getattr("FloatOperation")?;
        Ok(Self {
            inner,
            rounding,
            clamp,
            capitals: source.getattr("capitals")?.extract()?,
            float_trap: traps.get_item(&float)?.is_truthy()?,
            flags: Mutex::new(Flags {
                status,
                float: flags.get_item(&float)?.is_truthy()?,
            }),
        })
    }

    /// Significant digits of precision.
    #[getter]
    fn precision(&self) -> usize {
        self.inner.precision()
    }

    /// Python rounding mode string.
    #[getter]
    fn rounding(&self) -> &'static str {
        self.rounding
    }

    /// Snapshot of the Python signal flags.
    #[getter]
    fn flags<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.to_decimal_context(py)?
            .getattr("flags")?
            .call_method0("copy")
    }

    /// Snapshot of the Python signal traps.
    #[getter]
    fn traps<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.to_decimal_context(py)?
            .getattr("traps")?
            .call_method0("copy")
    }

    /// Clear sticky flags while retaining the trap mask.
    pub(crate) fn clear_flags(&self) {
        *self.lock() = Flags {
            status: Status::EMPTY,
            float: false,
        };
    }

    /// Return an independent copy with the current flags.
    pub(crate) fn copy(&self) -> Self {
        Self {
            flags: Mutex::new(*self.lock()),
            ..*self
        }
    }

    fn __copy__(&self) -> Self {
        self.copy()
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<impl IntoPyObject<'py>> {
        let source = slf.get().to_decimal_context(slf.py())?;
        Ok((slf.get_type(), (source,)))
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Class::wrap(&self.to_decimal_context(py)?, "Context")
    }

    /// Export an independent decimal.Context with current flags and traps.
    pub(crate) fn to_decimal_context<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let decimal = py.import("decimal")?;
        let signals = |status: Status, float: bool| -> PyResult<_> {
            let mut entries = Vec::new();
            for (name, bit) in SIGNALS {
                if status.contains(bit) {
                    entries.push(decimal.getattr(name)?);
                }
            }
            if float {
                entries.push(decimal.getattr("FloatOperation")?);
            }
            PyList::new(py, entries)
        };
        let (emin, emax) = self.inner.exponents();
        let flags = *self.lock();
        decimal.getattr("Context")?.call1((
            self.precision(),
            self.rounding,
            emin,
            emax,
            self.capitals,
            self.clamp,
            signals(flags.status, flags.float)?,
            signals(self.inner.traps, self.float_trap)?,
        ))
    }

    /// Add.
    fn add(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.add(a, b))
    }

    /// Subtract the second operand.
    fn subtract(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.sub(a, b))
    }

    /// Multiply.
    fn multiply(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.mul(a, b))
    }

    /// Divide.
    fn divide(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.div(a, b))
    }

    /// Divide and truncate to an integer.
    fn divide_int(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, quotient)
    }

    /// Return the remainder with the sign of the dividend.
    fn remainder(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.rem(a, b))
    }

    /// Return the results of divide_int and remainder.
    fn divmod(
        &self,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
    ) -> PyResult<(PyDecimal, PyDecimal)> {
        let (x, y) = (operand::require(a)?, operand::require(b)?);
        let digits = x.precision().max(y.precision());
        self.compute(a.py(), digits, |cx| div_rem(cx, &x, &y))
            .map(|(q, r)| (PyDecimal(q), PyDecimal(r)))
    }

    /// Raise the first operand to the power of the second.
    fn power(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| cx.pow(a, b))
    }

    /// Round, like the unary plus operator.
    fn plus(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, Context::plus)
    }

    /// Negate and round.
    fn minus(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, Context::minus)
    }

    /// Round the magnitude.
    fn abs(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, Context::abs)
    }

    /// Round the first operand to the exponent of the second.
    fn quantize(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, Context::quantize_like)
    }

    /// Compute a * b + c with one rounding.
    pub(crate) fn fma(
        &self,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
        c: &Bound<'_, PyAny>,
    ) -> PyResult<PyDecimal> {
        let (x, y, z) = (
            operand::require(a)?,
            operand::require(b)?,
            operand::require(c)?,
        );
        let digits = x.precision().max(y.precision()).max(z.precision());
        self.compute(a.py(), digits, |cx| cx.fma(&*x, &*y, &*z))
            .map(PyDecimal)
    }

    /// Return the square root, rounded half to even.
    fn sqrt(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.sqrt(a))
    }

    /// Return the natural exponential, rounded half to even.
    fn exp(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.exp(a))
    }

    /// Return the natural logarithm, rounded half to even.
    fn ln(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.ln(a))
    }

    /// Return the base-ten logarithm, rounded half to even.
    fn log10(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, log10)
    }

    /// Return the Euclidean norm, rounded half to even.
    fn hypot(&self, a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(a, b, |cx, a, b| {
            // The core uses the context mode if an operand is zero.
            cx.rounding = Rounding::HalfEven;
            cx.hypot(a, b)
        })
    }

    /// Return the real cube root.
    fn cbrt(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.cbrt(a))
    }

    /// Raise two to a power.
    fn exp2(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.exp2(a))
    }

    /// Return exp(a) - 1 without cancellation.
    fn expm1(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.exp_m1(a))
    }

    /// Return the base-two logarithm.
    fn log2(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.log2(a))
    }

    /// Return ln(1 + a) without cancellation.
    fn log1p(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.ln_1p(a))
    }

    /// Return the sine of an angle in radians.
    fn sin(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.sin(a))
    }

    /// Return the cosine of an angle in radians.
    fn cos(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.cos(a))
    }

    /// Return the tangent of an angle in radians.
    fn tan(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.tan(a))
    }

    /// Return the inverse sine in radians.
    fn asin(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.asin(a))
    }

    /// Return the inverse cosine in radians.
    fn acos(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.acos(a))
    }

    /// Return the inverse tangent in radians.
    fn atan(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.atan(a))
    }

    /// Return the angle of the point (x, y) in radians.
    fn atan2(&self, y: &Bound<'_, PyAny>, x: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.binary(y, x, |cx, y, x| cx.atan2(y, x))
    }

    /// Return the hyperbolic sine.
    fn sinh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.sinh(a))
    }

    /// Return the hyperbolic cosine.
    fn cosh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.cosh(a))
    }

    /// Return the hyperbolic tangent.
    fn tanh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.tanh(a))
    }

    /// Return the inverse hyperbolic sine.
    fn asinh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.asinh(a))
    }

    /// Return the inverse hyperbolic cosine.
    fn acosh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.acosh(a))
    }

    /// Return the inverse hyperbolic tangent.
    fn atanh(&self, a: &Bound<'_, PyAny>) -> PyResult<PyDecimal> {
        self.unary(a, |cx, a| cx.atanh(a))
    }

    /// Return the circle constant.
    fn pi(&self, py: Python<'_>) -> PyResult<PyDecimal> {
        self.compute(py, 0, Context::pi).map(PyDecimal)
    }
}

impl PyContext {
    /// No code panics while it holds the lock, so poison cannot occur.
    fn lock(&self) -> MutexGuard<'_, Flags> {
        self.flags.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Whether strings use a capital E.
    pub(crate) const fn capitals(&self) -> bool {
        self.capitals != 0
    }

    /// Record a comparison with a float. Only an ordering honors the trap.
    pub(crate) fn float_operation(&self, py: Python<'_>, trap: bool) -> PyResult<()> {
        self.lock().float = true;
        if trap && self.float_trap {
            return Err(signal(py, "FloatOperation")?);
        }
        Ok(())
    }

    /// Convert an operand and compute with it.
    pub(crate) fn unary(
        &self,
        a: &Bound<'_, PyAny>,
        op: impl FnOnce(&mut Context, &Decimal) -> Decimal + Send,
    ) -> PyResult<PyDecimal> {
        let x = operand::require(a)?;
        self.compute(a.py(), x.precision(), |cx| op(cx, &x))
            .map(PyDecimal)
    }

    /// Convert two operands and compute with them.
    pub(crate) fn binary(
        &self,
        a: &Bound<'_, PyAny>,
        b: &Bound<'_, PyAny>,
        op: impl FnOnce(&mut Context, &Decimal, &Decimal) -> Decimal + Send,
    ) -> PyResult<PyDecimal> {
        let (x, y) = (operand::require(a)?, operand::require(b)?);
        let digits = x.precision().max(y.precision());
        self.compute(a.py(), digits, |cx| op(cx, &x, &y))
            .map(PyDecimal)
    }

    /// Run one operation, add its conditions to the sticky flags and raise
    /// the first trapped one. `digits` is the size of the longest operand.
    pub(crate) fn compute<T: Send>(
        &self,
        py: Python<'_>,
        digits: usize,
        op: impl FnOnce(&mut Context) -> T + Send,
    ) -> PyResult<T> {
        // A flag already set before this operation must never retrigger a trap.
        let mut local = self.inner;
        let value = if digits.max(local.precision()) >= DETACH {
            py.detach(|| op(&mut local))
        } else {
            op(&mut local)
        };
        let raised = local.status();
        self.lock().status |= raised;
        // Conversion syntax, invalid context and invalid integer division
        // also set INVALID_OPERATION. The remaining native-only conditions
        // have no Python flag and must never disappear in a quiet result.
        if raised.intersects(Status::INSUFFICIENT_STORAGE | Status::LOST_DIGITS) {
            return Err(PyOverflowError::new_err(raised.to_string()));
        }
        if let Err(trapped) = local.check() {
            for (name, bit) in SIGNALS {
                if trapped.contains(bit) {
                    return Err(signal(py, name)?);
                }
            }
        }
        Ok(value)
    }
}

/// Build one of the exceptions that decimal defines.
fn signal(py: Python<'_>, name: &str) -> PyResult<PyErr> {
    Ok(PyErr::from_value(
        py.import("decimal")?.getattr(name)?.call0()?,
    ))
}
