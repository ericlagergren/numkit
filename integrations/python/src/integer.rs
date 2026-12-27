//! Python integers of any size.
use numkit::{BigInt, BigUint};
use pyo3::{
    Bound, IntoPyObject, PyAny, PyResult, Python,
    types::{PyAnyMethods, PyBytes, PyInt},
};

/// Read a magnitude through the arbitrary-size integer protocol. Decimal
/// text is subject to the interpreter's integer-string digit limit.
pub(crate) fn magnitude(value: &Bound<'_, PyAny>) -> PyResult<BigUint> {
    let bits: usize = value.call_method0("bit_length")?.extract()?;
    let bytes = value.call_method1("to_bytes", (bits.div_ceil(8), "little"))?;
    Ok(BigUint::from_bytes_le(bytes.extract()?))
}

/// Import a signed integer exactly.
pub(crate) fn import(value: &Bound<'_, PyAny>) -> PyResult<BigInt> {
    if let Ok(n) = value.extract::<i64>() {
        return Ok(n.into());
    }
    let abs = BigInt::from(magnitude(&value.abs()?)?);
    Ok(if value.lt(0)? { -abs } else { abs })
}

/// Export a signed integer exactly.
pub(crate) fn export<'py>(py: Python<'py>, n: &BigInt) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(n) = i64::try_from(n) {
        return Ok(n.into_pyobject(py)?.into_any());
    }
    let bytes = PyBytes::new(py, &n.magnitude().to_bytes_le());
    let abs = py
        .get_type::<PyInt>()
        .call_method1("from_bytes", (bytes, "little"))?;
    if *n < BigInt::ZERO {
        abs.neg()
    } else {
        Ok(abs)
    }
}
