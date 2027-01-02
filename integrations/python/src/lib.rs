//! Decimal and rational arithmetic for Python, with exact interchange with
//! the standard decimal and fractions modules.
use pyo3::{
    Bound, PyAny, PyResult, Python,
    exceptions::PyTypeError,
    prelude::wrap_pyfunction,
    pymodule,
    sync::PyOnceLock,
    types::{PyAnyMethods, PyModule, PyModuleMethods, PyType},
};

mod arrow;
mod context;
mod current;
mod decimal;
mod integer;
mod operand;
mod rational;
mod scaled;
mod ufuncs;

use context::PyContext;
use decimal::PyDecimal;
use rational::PyRational;
use scaled::PyScaled;

#[pymodule]
fn numkit_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyDecimal>()?;
    m.add_class::<PyRational>()?;
    m.add_class::<PyScaled>()?;
    m.add_class::<PyContext>()?;
    m.add_function(wrap_pyfunction!(ufuncs::scaled_ufuncs, m)?)?;
    m.add_function(wrap_pyfunction!(current::getcontext, m)?)?;
    m.add_function(wrap_pyfunction!(current::setcontext, m)?)?;
    m.add_function(wrap_pyfunction!(current::localcontext, m)?)?;
    m.add_function(wrap_pyfunction!(rational::restore, m)?)?;
    m.add_function(wrap_pyfunction!(arrow::arrow_rescale, m)?)?;
    // Python's own numbers then recognize these as comparison operands.
    let py = m.py();
    let numbers = py.import("numbers")?;
    numbers
        .getattr("Number")?
        .call_method1("register", (py.get_type::<PyDecimal>(),))?;
    numbers
        .getattr("Number")?
        .call_method1("register", (py.get_type::<PyScaled>(),))?;
    numbers
        .getattr("Rational")?
        .call_method1("register", (py.get_type::<PyRational>(),))?;
    Ok(())
}

/// A standard library class, looked up once.
struct Class {
    module: &'static str,
    name: &'static str,
    cell: PyOnceLock<pyo3::Py<PyType>>,
}

impl Class {
    /// Name a class without importing its module.
    const fn new(module: &'static str, name: &'static str) -> Self {
        Self {
            module,
            name,
            cell: PyOnceLock::new(),
        }
    }

    /// Import the class on first use.
    fn get<'py>(&self, py: Python<'py>) -> PyResult<&Bound<'py, PyType>> {
        self.cell.import(py, self.module, self.name)
    }

    /// Test for an instance, including subclasses.
    fn matches(&self, value: &Bound<'_, PyAny>) -> PyResult<bool> {
        let class = self.get(value.py())?;
        Ok(value.is_exact_instance(class) || value.is_instance(class)?)
    }

    /// Reject any other type.
    fn require(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        if self.matches(value)? {
            return Ok(());
        }
        Err(PyTypeError::new_err(format!(
            "expected {}.{}",
            self.module, self.name
        )))
    }

    /// Render a standard value inside the constructor that imports it.
    fn wrap(value: &Bound<'_, PyAny>, name: &str) -> PyResult<String> {
        Ok(format!("numkit_py.{name}({})", value.repr()?))
    }
}

static DECIMAL: Class = Class::new("decimal", "Decimal");
static CONTEXT: Class = Class::new("decimal", "Context");
static FRACTION: Class = Class::new("fractions", "Fraction");
static RATIONAL: Class = Class::new("numbers", "Rational");
