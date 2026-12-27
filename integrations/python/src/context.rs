//! Map shared Python decimal metadata and signals.
use numkit::{Context, Decimal, Rounding, Status};
use pyo3::{
    Bound, PyAny, PyErr, PyResult, Python,
    exceptions::{PyOverflowError, PyValueError},
    pyclass, pymethods,
    types::{PyAnyMethods, PyList},
};

use crate::{PyDecimal, require};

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

/// Independent copy of a decimal.Context with sticky flags and immediate traps.
#[pyclass(name = "Context", module = "numkit_py")]
pub(super) struct PyContext {
    inner: Context,
    rounding: &'static str,
    capitals: u8,
    clamp: u8,
    float_flag: bool,
    float_trap: bool,
}

#[pymethods]
impl PyContext {
    #[new]
    fn new(source: &Bound<'_, PyAny>) -> PyResult<Self> {
        require(source, "decimal", "Context")?;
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
        for (name, bit) in SIGNALS {
            let signal = decimal.getattr(name)?;
            if flags.get_item(&signal)?.is_truthy()? {
                inner.raise(bit);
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
            float_flag: flags.get_item(&float)?.is_truthy()?,
            float_trap: traps.get_item(&float)?.is_truthy()?,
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
    fn clear_flags(&mut self) {
        self.inner.clear_status();
        self.float_flag = false;
    }

    /// Export an independent decimal.Context with current flags and traps.
    fn to_decimal_context<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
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
        decimal.getattr("Context")?.call1((
            self.precision(),
            self.rounding,
            emin,
            emax,
            self.capitals,
            self.clamp,
            signals(self.inner.status(), self.float_flag)?,
            signals(self.inner.traps, self.float_trap)?,
        ))
    }

    /// Divide two numkit decimals and update the sticky flags.
    fn divide(&mut self, py: Python<'_>, a: &PyDecimal, b: &PyDecimal) -> PyResult<PyDecimal> {
        self.compute(py, |cx| cx.div(&a.0, &b.0))
    }
}

impl PyContext {
    pub(super) fn compute(
        &mut self,
        py: Python<'_>,
        op: impl FnOnce(&mut Context) -> Decimal,
    ) -> PyResult<PyDecimal> {
        // A flag already set before this operation must never retrigger a trap.
        let mut local = self.inner;
        local.clear_status();
        let value = op(&mut local);
        let raised = local.status();
        self.inner.raise(raised);
        // Conversion syntax, invalid context and invalid integer division
        // also set INVALID_OPERATION. The remaining native-only conditions
        // have no Python flag and must never disappear in a quiet result.
        if raised.intersects(Status::INSUFFICIENT_STORAGE | Status::LOST_DIGITS) {
            return Err(PyOverflowError::new_err(raised.to_string()));
        }
        if let Err(trapped) = local.check() {
            for (name, bit) in SIGNALS {
                if trapped.contains(bit) {
                    return Err(PyErr::from_value(
                        py.import("decimal")?.getattr(name)?.call0()?,
                    ));
                }
            }
        }
        Ok(PyDecimal(value))
    }
}
