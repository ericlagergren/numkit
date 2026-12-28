//! Optional NumPy object loops over the same Scaled128 methods as scalar callers.
use pyo3::{
    Bound, PyAny, PyResult, Python,
    exceptions::PyAttributeError,
    pyfunction,
    types::{PyAnyMethods, PyDict, PyDictMethods},
};

use crate::{context::PyContext, scaled::PyScaled};

/// Return a namespace of NumPy object ufuncs over Scaled128 values.
///
/// from_decimal(x) and to_decimal(x) convert decimal.Decimal values exactly.
/// rescale(x, scale), div_to(x, divisor, scale) and
/// mul_div_to(x, factor, divisor, scale) round once at a signed scale.
/// Each arithmetic operation uses the supplied numkit context by reference
/// or looks up the current one when evaluating each element.
///
/// Inputs broadcast. Supply an initialized object array as out when using
/// where to preserve masked positions. Exceptions can leave out partially
/// written and flags set for elements visited in NumPy traversal order.
#[pyfunction]
#[pyo3(signature = (context=None))]
pub(crate) fn scaled_ufuncs<'py>(
    py: Python<'py>,
    context: Option<Bound<'py, PyContext>>,
) -> PyResult<Bound<'py, PyAny>> {
    let frompyfunc = py.import("numpy")?.getattr("frompyfunc")?;
    let namespace = py.import("types")?.getattr("SimpleNamespace")?.call0()?;
    let scaled = py.get_type::<PyScaled>();
    let partial = py.import("functools")?.getattr("partial")?;
    let kwargs = PyDict::new(py);
    let arithmetic = if let Some(ctx) = context {
        kwargs.set_item("context", ctx)?;
        "Each element uses the supplied numkit context."
    } else {
        "Each element uses the current numkit context."
    };

    for (name, args, arity, action) in [
        (
            "from_decimal",
            "x",
            1,
            "Convert decimal.Decimal to Scaled128 exactly.",
        ),
        (
            "to_decimal",
            "x",
            1,
            "Convert Scaled128 to decimal.Decimal exactly.",
        ),
        (
            "rescale",
            "x, scale",
            2,
            "Round Scaled128 x at the given scale.",
        ),
        (
            "div_to",
            "x, divisor, scale",
            3,
            "Round Scaled128 x / divisor once at scale.",
        ),
        (
            "mul_div_to",
            "x, factor, divisor, scale",
            4,
            "Round Scaled128 x * factor / divisor once at scale.",
        ),
    ] {
        let mut method = scaled.getattr(name)?;
        let mode = if arity == 1 {
            "Conversion is independent of the arithmetic context."
        } else {
            if !kwargs.is_empty() {
                method = partial.call((method,), Some(&kwargs))?;
                method.setattr("__name__", name)?;
            }
            arithmetic
        };
        let ufunc = frompyfunc.call1((method, arity, 1))?;
        let doc = format!(
            "{name}({args}, /, out=None, *, where=True, ...)\n\n{action} {mode}\nReturns object values. Supply out to preserve masked positions."
        );
        // NumPy 1.x exposes read-only ufunc docs. Keep its generated
        // signature there and document the operands on the factory too.
        if let Err(error) = ufunc.setattr("__doc__", doc)
            && !error.is_instance_of::<PyAttributeError>(py)
        {
            return Err(error);
        }
        namespace.setattr(name, ufunc)?;
    }
    Ok(namespace)
}
