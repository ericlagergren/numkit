//! The current context used by operators.
use pyo3::{
    Bound, Py, PyAny, PyResult, Python,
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
    context_var(py, &VARIABLE, "numkit_py.context")
}

// Each task needs its own stack, even when two tasks enter the same manager.
// Immutable frames can be shared safely when Python copies a context.
fn stack(py: Python<'_>) -> PyResult<&Bound<'_, PyAny>> {
    static STACK: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    context_var(py, &STACK, "numkit_py.localcontext_stack")
}

fn context_var<'py>(
    py: Python<'py>,
    cell: &'static PyOnceLock<Py<PyAny>>,
    name: &str,
) -> PyResult<&'py Bound<'py, PyAny>> {
    cell.get_or_try_init(py, || {
        py.import("contextvars")?
            .getattr("ContextVar")?
            .call1((name,))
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
    })
}

/// Context manager returned by localcontext.
#[pyclass(module = "numkit_py", frozen)]
pub(crate) struct LocalContext {
    context: Py<PyContext>,
}

#[pymethods]
impl LocalContext {
    fn __enter__(slf: &Bound<'_, Self>) -> PyResult<Py<PyContext>> {
        let py = slf.py();
        let stack = stack(py)?;
        let parent = stack.call_method1("get", (py.None(),))?;
        let outer = get(py)?;
        stack.call_method1("set", ((slf, outer, parent),))?;
        setcontext(slf.get().context.bind(py))?;
        Ok(slf.get().context.clone_ref(py))
    }

    #[pyo3(signature = (*_args))]
    fn __exit__(slf: &Bound<'_, Self>, _args: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = slf.py();
        let stack = stack(py)?;
        let frame = stack.call_method1("get", (py.None(),))?;
        if frame.is_none() || !frame.get_item(0)?.is(slf) {
            return Err(PyRuntimeError::new_err("the context is not active"));
        }
        let outer = frame.get_item(1)?.cast_into::<PyContext>()?;
        stack.call_method1("set", (frame.get_item(2)?,))?;
        setcontext(&outer)
    }
}
