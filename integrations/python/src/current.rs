//! The current context used by operators.
use pyo3::{
    Bound, Py, PyAny, PyRefMut, PyResult, Python,
    exceptions::PyRuntimeError,
    pyclass, pyfunction, pymethods,
    sync::PyOnceLock,
    types::{PyAnyMethods, PyDict, PyDictMethods},
};

use crate::{CONTEXT, context::PyContext};

/// Hold the current context in a contextvars.ContextVar, so that each
/// thread and asyncio task can have its own.
fn variable(py: Python<'_>) -> PyResult<&Bound<'_, PyAny>> {
    static VARIABLE: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    VARIABLE
        .get_or_try_init(py, || {
            py.import("contextvars")?
                .getattr("ContextVar")?
                .call1(("numkit_py.context",))
                .map(Bound::unbind)
        })
        .map(|x| x.bind(py))
}

/// Find the current context. A thread without one starts from a copy of
/// decimal.DefaultContext with clear flags.
pub(crate) fn get(py: Python<'_>) -> PyResult<Bound<'_, PyContext>> {
    let variable = variable(py)?;
    let value = variable.call_method1("get", (py.None(),))?;
    if !value.is_none() {
        return Ok(value.cast_into()?);
    }
    let context = PyContext::new(&py.import("decimal")?.getattr("DefaultContext")?)?;
    context.clear_flags();
    let context = Bound::new(py, context)?;
    variable.call_method1("set", (&context,))?;
    Ok(context)
}

/// Choose an explicit context, or else the current one.
pub(crate) fn or_current<'py>(
    py: Python<'py>,
    context: Option<Bound<'py, PyContext>>,
) -> PyResult<Bound<'py, PyContext>> {
    context.map_or_else(|| get(py), Ok)
}

/// Return the context that operators use in this thread or task.
#[pyfunction]
pub(crate) fn getcontext(py: Python<'_>) -> PyResult<Bound<'_, PyContext>> {
    get(py)
}

/// Make a numkit context current for this thread or task, without a copy.
#[pyfunction]
pub(crate) fn setcontext(context: &Bound<'_, PyContext>) -> PyResult<()> {
    variable(context.py())?.call_method1("set", (context,))?;
    Ok(())
}

/// Return a manager that makes a copy of a context current inside a with
/// statement. Keywords replace settings of the copy: prec, rounding, Emin,
/// Emax, capitals, clamp, flags and traps.
#[pyfunction]
#[pyo3(signature = (ctx=None, **kwargs))]
pub(crate) fn localcontext(
    py: Python<'_>,
    ctx: Option<&Bound<'_, PyAny>>,
    kwargs: Option<&Bound<'_, PyDict>>,
) -> PyResult<LocalContext> {
    let source = match ctx {
        None => get(py)?.get().copy(),
        Some(x) => match x.cast::<PyContext>() {
            Ok(x) => x.get().copy(),
            Err(_) => PyContext::new(x)?,
        },
    };
    let context = match kwargs {
        None => source,
        Some(kwargs) => {
            let source = source.to_decimal_context(py)?;
            let settings = PyDict::new(py);
            for name in [
                "prec", "rounding", "Emin", "Emax", "capitals", "clamp", "flags", "traps",
            ] {
                settings.set_item(name, source.getattr(name)?)?;
            }
            settings.update(kwargs.as_mapping())?;
            PyContext::new(&CONTEXT.get(py)?.call((), Some(&settings))?)?
        }
    };
    Ok(LocalContext {
        context: Py::new(py, context)?,
        saved: Vec::new(),
    })
}

/// Context manager returned by localcontext.
#[pyclass(module = "numkit_py")]
pub(crate) struct LocalContext {
    context: Py<PyContext>,
    /// One entry for each active with statement.
    saved: Vec<Py<PyContext>>,
}

#[pymethods]
impl LocalContext {
    fn __enter__(mut slf: PyRefMut<'_, Self>) -> PyResult<Py<PyContext>> {
        let py = slf.py();
        let saved = get(py)?.unbind();
        setcontext(slf.context.bind(py))?;
        slf.saved.push(saved);
        Ok(slf.context.clone_ref(py))
    }

    #[pyo3(signature = (*_args))]
    fn __exit__(mut slf: PyRefMut<'_, Self>, _args: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = slf.py();
        let saved = slf
            .saved
            .pop()
            .ok_or_else(|| PyRuntimeError::new_err("the context is not active"))?;
        setcontext(saved.bind(py))
    }
}
