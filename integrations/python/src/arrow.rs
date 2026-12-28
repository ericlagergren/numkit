//! Optional PyArrow decimal128 rescaling by logical row.
use numkit::{Context, Scaled128, Status};
use pyo3::{
    Bound, PyAny, PyResult,
    exceptions::{PyNotImplementedError, PyOverflowError, PyTypeError, PyValueError},
    pyfunction,
    types::{PyAnyMethods, PyBytes, PyBytesMethods, PyList, PyListMethods, PyModule},
};

use crate::{context::PyContext, current};

/// Each snapshot covers at most 64 KiB of values and 513 bytes of validity.
const WINDOW: usize = 4096;
const WIDTH: usize = size_of::<i128>();

struct Layout {
    scale: i32,
    limit: u128,
}

impl Layout {
    fn new(precision: i32, scale: i32) -> PyResult<Self> {
        if !(1..=38).contains(&precision) {
            return Err(PyValueError::new_err(
                "decimal128 requires precision 1 to 38",
            ));
        }
        Ok(Self {
            scale,
            limit: 10_u128.pow(precision as u32),
        })
    }
}

struct Kernel {
    source: Layout,
    target: Layout,
}

enum Failure {
    Source,
    Overflow,
}

impl Kernel {
    fn convert(&self, coefficient: i128, cx: &mut Context) -> Result<i128, Failure> {
        if coefficient.unsigned_abs() >= self.source.limit {
            return Err(Failure::Source);
        }
        if self.source.scale == self.target.scale && coefficient.unsigned_abs() < self.target.limit
        {
            return Ok(coefficient);
        }
        if let Ok((value, flags)) = Scaled128::new(coefficient, self.source.scale)
            .rescale_with_status(self.target.scale, cx.rounding)
        {
            cx.raise(flags);
            if value.coefficient().unsigned_abs() < self.target.limit {
                return Ok(value.coefficient());
            }
        }
        // All i32 scales are valid for Scaled128. An unrepresentable
        // coefficient and an excess of Arrow digits both overflow.
        cx.raise(Status::OVERFLOW);
        Err(Failure::Overflow)
    }
}

/// A Python bytes snapshot prevents aliasing a writable Arrow buffer
/// while Rust is detached from the interpreter.
fn snapshot<'py>(
    buffer: &Bound<'py, PyAny>,
    start: usize,
    len: usize,
) -> PyResult<Bound<'py, PyBytes>> {
    let bytes = buffer
        .call_method1("slice", (start, len))?
        .call_method0("to_pybytes")?
        .cast_into::<PyBytes>()?;
    if bytes.as_bytes().len() != len {
        return Err(PyValueError::new_err("short decimal128 buffer"));
    }
    Ok(bytes)
}

struct Chunk<'a, 'py> {
    kernel: &'a Kernel,
    context: &'a PyContext,
    values: Bound<'py, PyAny>,
    validity: Bound<'py, PyAny>,
    offset: usize,
    base: usize,
    len: usize,
    null_count: usize,
}

impl Chunk<'_, '_> {
    /// With no destination, validate every visible coefficient before
    /// sharing the original buffers. Otherwise, compact both at offset zero.
    fn scan(&self, mut output: Option<(&mut [u8], &mut [u8])>) -> PyResult<()> {
        let py = self.values.py();
        let kernel = self.kernel;
        let mut nulls = 0;
        for start in (0..self.len).step_by(WINDOW) {
            let n = WINDOW.min(self.len - start);
            let offset = self.offset + start;
            let bit = offset % 8;
            let validity = (!self.validity.is_none())
                .then(|| snapshot(&self.validity, offset / 8, (bit + n).div_ceil(8)))
                .transpose()?;
            let mask = validity.as_ref().map(PyBytesMethods::as_bytes);
            let values = snapshot(&self.values, offset * WIDTH, n * WIDTH)?;
            let bytes = values.as_bytes();
            let base = self.base;
            let mut row = base + start;
            let result = self.context.compute(py, n * 38, |cx| {
                for (i, &word) in bytes.as_chunks::<WIDTH>().0.iter().enumerate() {
                    if mask.is_some_and(|b| b[(bit + i) / 8] & (1 << ((bit + i) % 8)) == 0) {
                        nulls += 1;
                        continue;
                    }
                    let index = start + i;
                    row = base + index;
                    let coefficient = kernel.convert(i128::from_le_bytes(word), cx)?;
                    // Stop before a later row can contribute flags or
                    // override the first trap. compute merges the flags.
                    if cx.check().is_err() {
                        break;
                    }
                    if let Some((dst, bits)) = &mut output {
                        dst[index * WIDTH..(index + 1) * WIDTH]
                            .copy_from_slice(&coefficient.to_le_bytes());
                        if !bits.is_empty() {
                            bits[index / 8] |= 1 << (index % 8);
                        }
                    }
                }
                Ok(())
            });
            let err = match result {
                Ok(Ok(())) => continue,
                Ok(Err(Failure::Source)) => {
                    PyValueError::new_err(format!("row {row} exceeds source precision"))
                }
                Ok(Err(Failure::Overflow)) => {
                    PyOverflowError::new_err(format!("row {row} exceeds target precision"))
                }
                Err(err) => err,
            };
            err.value(py).setattr("row", row)?;
            return Err(err);
        }
        if nulls != self.null_count {
            return Err(PyValueError::new_err("inconsistent decimal128 null count"));
        }
        Ok(())
    }
}

fn chunk<'py>(
    pa: &Bound<'py, PyModule>,
    array: &Bound<'py, PyAny>,
    target: &Bound<'py, PyAny>,
    kernel: &Kernel,
    context: &PyContext,
    base: usize,
) -> PyResult<Bound<'py, PyAny>> {
    let py = pa.py();
    if !array.getattr("is_cpu")?.is_truthy()? {
        return Err(PyNotImplementedError::new_err(
            "decimal128 requires CPU buffers",
        ));
    }
    array.call_method0("validate")?;
    let buffers = array.call_method0("buffers")?;
    let chunk = Chunk {
        kernel,
        context,
        base,
        validity: buffers.get_item(0)?,
        values: buffers.get_item(1)?,
        offset: array.getattr("offset")?.extract()?,
        len: array.len()?,
        null_count: array.getattr("null_count")?.extract()?,
    };
    let n = chunk.len;
    let offset = chunk.offset;
    if offset
        .checked_add(n)
        .is_none_or(|end| end > isize::MAX as usize / WIDTH)
    {
        return Err(PyOverflowError::new_err("decimal128 byte length overflow"));
    }
    let class = pa.getattr("Array")?;
    if kernel.source.scale == kernel.target.scale {
        chunk.scan(None)?;
        return class.call_method1("from_buffers", (target, n, buffers, -1, offset));
    }
    let mut bitmap = None;
    let values = PyBytes::new_with(py, n * WIDTH, |out| {
        if chunk.null_count == 0 {
            chunk.scan(Some((out, &mut [])))?;
        } else {
            bitmap = Some(PyBytes::new_with(py, n.div_ceil(8), |bits| {
                chunk.scan(Some((out, bits)))
            })?);
        }
        Ok(())
    })?;
    let validity = bitmap
        .map(|bits| pa.call_method1("py_buffer", (bits,)))
        .transpose()?;
    let data = pa.call_method1("py_buffer", (values,))?;
    class.call_method1(
        "from_buffers",
        (target, n, (validity, data), chunk.null_count),
    )
}

/// Rescale a PyArrow decimal128 Array or ChunkedArray using a numkit context.
///
/// Precision must be 1..38. Scale is a signed 32-bit integer. Equal scales
/// share validated buffers with the source. Treat shared storage as immutable.
/// A failing coefficient or trap has a zero-based row across all chunks.
#[pyfunction]
#[pyo3(signature = (array, precision, scale, context=None))]
pub(crate) fn arrow_rescale<'py>(
    array: &Bound<'py, PyAny>,
    precision: i32,
    scale: i32,
    context: Option<Bound<'py, PyContext>>,
) -> PyResult<Bound<'py, PyAny>> {
    if cfg!(target_endian = "big") {
        return Err(PyNotImplementedError::new_err(
            "decimal128 requires little-endian storage",
        ));
    }
    let py = array.py();
    let pa = py.import("pyarrow")?;
    let chunked = array.is_instance(&pa.getattr("ChunkedArray")?)?;
    if !(chunked || array.is_instance(&pa.getattr("Array")?)?)
        || !array
            .getattr("type")?
            .is_instance(&pa.getattr("Decimal128Type")?)?
    {
        return Err(PyTypeError::new_err(
            "expected a PyArrow decimal128 Array or ChunkedArray",
        ));
    }
    let ty = array.getattr("type")?;
    let kernel = Kernel {
        source: Layout::new(
            ty.getattr("precision")?.extract()?,
            ty.getattr("scale")?.extract()?,
        )?,
        target: Layout::new(precision, scale)?,
    };
    let target = pa.call_method1("decimal128", (precision, scale))?;
    let context = current::or_current(py, context)?;
    if !chunked {
        return chunk(&pa, array, &target, &kernel, context.get(), 0);
    }
    let chunks = PyList::empty(py);
    let mut base: usize = 0;
    for source in array.call_method0("iterchunks")?.try_iter()? {
        let source = source?;
        let end = base
            .checked_add(source.len()?)
            .ok_or_else(|| PyOverflowError::new_err("decimal128 row offset overflow"))?;
        chunks.append(chunk(&pa, &source, &target, &kernel, context.get(), base)?)?;
        base = end;
    }
    pa.call_method1("chunked_array", (chunks, target))
}
