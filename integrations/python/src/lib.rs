//! Exact Python interchange for numkit fractions, decimals and contexts.
use pyo3::{
    Bound, PyAny, PyResult, Python,
    exceptions::PyTypeError,
    pymodule,
    sync::PyOnceLock,
    types::{PyAnyMethods, PyModule, PyModuleMethods, PyType},
};

mod context;
mod decimal;
mod integer;
mod rational;

use context::PyContext;
use decimal::PyDecimal;
use rational::PyRational;

#[pymodule]
fn numkit_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyDecimal>()?;
    m.add_class::<PyRational>()?;
    m.add_class::<PyContext>()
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
}

static DECIMAL: Class = Class::new("decimal", "Decimal");
static CONTEXT: Class = Class::new("decimal", "Context");
static FRACTION: Class = Class::new("fractions", "Fraction");
