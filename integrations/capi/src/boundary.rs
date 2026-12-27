//! Panic containment and the only code that touches pointers from C.

use core::{
    ffi::c_char,
    fmt::{self, Write},
    ptr, slice,
};
use std::panic::{UnwindSafe, catch_unwind};

use numkit::{DecimalInterchange, Rounding, Status};

use crate::abi::{
    Error, NUMKIT_STATUS_INTERNAL, NUMKIT_STATUS_INVALID_CONTEXT, NUMKIT_STATUS_INVALID_OPERATION,
    rounding, status_bits,
};

/// Run a floating-point operation with one or more results. A bad mode or a
/// contained panic returns `nan` and the matching condition.
pub fn guard<T>(
    nan: T,
    mode: i32,
    f: impl FnOnce(Rounding) -> (T, Status) + UnwindSafe,
) -> (T, u32) {
    let Some(mode) = rounding(mode) else {
        return (
            nan,
            NUMKIT_STATUS_INVALID_CONTEXT | NUMKIT_STATUS_INVALID_OPERATION,
        );
    };
    match catch_unwind(|| f(mode)) {
        Ok((z, status)) => (z, status_bits(status)),
        Err(_) => (nan, NUMKIT_STATUS_INTERNAL),
    }
}

/// Run a floating-point operation with one result.
pub fn evaluate<T: DecimalInterchange>(
    mode: i32,
    f: impl FnOnce(Rounding) -> (T, Status) + UnwindSafe,
) -> (T, u32) {
    guard(T::NAN, mode, f)
}

/// Run a fixed-point operation, turning a panic into an error.
pub fn attempt<T, E: Into<Error>>(
    f: impl FnOnce() -> Result<T, E> + UnwindSafe,
) -> Result<T, Error> {
    match catch_unwind(f) {
        Ok(result) => result.map_err(Into::into),
        Err(_) => Err(Error::Internal),
    }
}

/// Merge conditions into the caller's word.
///
/// # Safety
///
/// `flags` must be null or point to an initialized `uint32_t` that nothing
/// else accesses during the call.
pub unsafe fn raise(flags: *mut u32, status: u32) {
    // SAFETY: the caller guarantees that a pointer other than null is valid
    // for reads and writes.
    if let Some(flags) = unsafe { flags.as_mut() } {
        *flags |= status;
    }
}

/// Store a value unless the pointer is null.
///
/// # Safety
///
/// `out` must be null or valid for writing one `T`.
pub unsafe fn store<T>(out: *mut T, value: T) {
    if !out.is_null() {
        // SAFETY: the pointer is not null, so the caller guarantees that it
        // is valid for a write. Nothing is read or dropped.
        unsafe { out.write(value) }
    }
}

/// Store a fixed-point result and return its error code. The destination
/// keeps its value on error.
///
/// # Safety
///
/// `out` must be null or valid for writing one `U`.
pub unsafe fn deliver<T, U: From<T>, E: Into<Error>>(
    out: *mut U,
    f: impl FnOnce() -> Result<T, E> + UnwindSafe,
) -> Error {
    if out.is_null() {
        return Error::NullPointer;
    }
    match attempt(f) {
        Ok(value) => {
            // SAFETY: the caller guarantees that the pointer is writable.
            unsafe { store(out, value.into()) };
            Error::None
        }
        Err(error) => error,
    }
}

/// Borrow text from C. None if it is not UTF-8 or longer than an object can
/// be. Null reads as empty text, whatever the length.
///
/// # Safety
///
/// `text` must be null or valid for reading `len` bytes, which nothing may
/// modify while the result is in use.
pub unsafe fn borrow<'a>(text: *const c_char, len: usize) -> Option<&'a str> {
    if text.is_null() {
        return Some("");
    }
    isize::try_from(len).ok()?;
    // SAFETY: the pointer is not null and the length fits isize. The caller
    // guarantees that the bytes are readable and stay unchanged.
    let bytes = unsafe { slice::from_raw_parts(text.cast::<u8>(), len) };
    str::from_utf8(bytes).ok()
}

/// A short text on the stack.
struct Text {
    /// Storage for the longest result, checked by the C tests.
    bytes: [u8; 64],
    /// Bytes in use.
    len: usize,
}

impl Write for Text {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        let end = self.len.checked_add(s.len()).ok_or(fmt::Error)?;
        self.bytes
            .get_mut(self.len..end)
            .ok_or(fmt::Error)?
            .copy_from_slice(s.as_bytes());
        self.len = end;
        Ok(())
    }
}

/// Render a value. None if formatting failed, which would be a defect.
fn render(value: impl fmt::Display + UnwindSafe) -> Option<Text> {
    catch_unwind(move || {
        let mut text = Text {
            bytes: [0; 64],
            len: 0,
        };
        write!(text, "{value}").ok().map(|()| text)
    })
    .ok()
    .flatten()
}

/// Format into the caller's buffer and return the length without the
/// terminator. If the text and its terminator do not fit, store an empty
/// string. A failure to format returns zero.
///
/// # Safety
///
/// `buf` must be null or valid for writing `size` bytes.
pub unsafe fn format(
    value: impl fmt::Display + UnwindSafe,
    buf: *mut c_char,
    size: usize,
) -> usize {
    let text = render(value);
    let bytes = text
        .as_ref()
        .and_then(|text| text.bytes.get(..text.len))
        .unwrap_or_default();
    // SAFETY: the caller upholds the same condition on the buffer.
    unsafe { copy(bytes, buf, size) }
}

/// Copy text of any length by the rules of [`format`].
///
/// # Safety
///
/// `buf` must be null or valid for writing `size` bytes and must not overlap
/// the text.
pub unsafe fn copy(text: &[u8], buf: *mut c_char, size: usize) -> usize {
    if buf.is_null() || size == 0 {
        return text.len();
    }
    let buf = buf.cast::<u8>();
    // A truncated number would be a different number.
    let shown = if text.len() < size { text } else { &[] };
    // SAFETY: the buffer is not null and holds at least one byte. The caller
    // rules out an overlap. The shown text is shorter than size, which leaves
    // room for the terminator.
    unsafe {
        ptr::copy_nonoverlapping(shown.as_ptr(), buf, shown.len());
        buf.add(shown.len()).write(0);
    }
    text.len()
}

#[cfg(test)]
mod tests {
    use numkit::{Bid64, ConversionError};

    use super::{Error, NUMKIT_STATUS_INTERNAL, attempt, evaluate, fmt, format, render};

    #[test]
    fn panics_are_contained() {
        let (z, status) = evaluate::<Bid64>(0, |_| panic!("expected by the test"));
        assert!(z.is_nan());
        assert_eq!(status, NUMKIT_STATUS_INTERNAL);

        let z = attempt(|| -> Result<(), ConversionError> { panic!("expected by the test") });
        assert_eq!(z, Err(Error::Internal));

        struct Broken;
        impl fmt::Display for Broken {
            fn fmt(&self, _: &mut fmt::Formatter<'_>) -> fmt::Result {
                panic!("expected by the test")
            }
        }
        let mut buf = [1; 4];
        // SAFETY: the buffer is local and has the stated size.
        let n = unsafe { format(Broken, buf.as_mut_ptr(), buf.len()) };
        assert_eq!((n, buf), (0, [0, 1, 1, 1]));
    }

    #[test]
    fn long_text_is_an_error() {
        assert!(render("0".repeat(64)).is_some());
        assert!(render("0".repeat(65)).is_none());
    }
}
