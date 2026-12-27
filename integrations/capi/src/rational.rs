//! Exact fractions. Revalidate both components on every call because C
//! callers can construct a fraction without going through a constructor.

use numkit::{ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256};

use crate::{
    abi::{Checked, Order},
    boundary::checked,
};

macro_rules! fraction {
    ($name:ident, $n:ty, $d:ty) => {
        /// A fraction. A zero denominator raises NUMKIT_ERROR_DIVISION_BY_ZERO.
        /// Wide components use least significant limbs first.
        #[repr(C)]
        #[derive(Clone, Copy)]
        pub struct $name {
            /// Signed numerator in two's complement.
            pub numerator: $n,
            /// Unsigned denominator.
            pub denominator: $d,
        }
    };
}

fraction!(Fraction32, i32, u32);
fraction!(Fraction64, i64, u64);
fraction!(Fraction128, [u64; 2], [u64; 2]);
fraction!(Fraction256, [u64; 4], [u64; 4]);

fn join([lo, hi]: [u64; 2]) -> u128 {
    u128::from(lo) | (u128::from(hi) << 64)
}

fn split(n: u128) -> [u64; 2] {
    [n as u64, (n >> 64) as u64]
}

macro_rules! components {
    ($word:ident, $core:ident, |$x:ident| $read:expr, |$n:ident, $d:ident| $write:expr) => {
        impl $word {
            fn read(self) -> Result<$core, ConversionError> {
                let $x = self;
                $read
            }
        }

        impl From<$core> for $word {
            fn from(value: $core) -> Self {
                let ($n, $d) = value.into_parts();
                let (numerator, denominator) = $write;
                Self {
                    numerator,
                    denominator,
                }
            }
        }
    };
}

components!(
    Fraction32,
    Rational32,
    |x| Rational32::new(x.numerator, x.denominator),
    |n, d| (n, d)
);
components!(
    Fraction64,
    Rational64,
    |x| Rational64::new(x.numerator, x.denominator),
    |n, d| (n, d)
);
components!(
    Fraction128,
    Rational128,
    |x| Rational128::new(join(x.numerator) as i128, join(x.denominator)),
    |n, d| (split(n as u128), split(d))
);
components!(
    Fraction256,
    Rational256,
    |x| Rational256::new(Fixed256::from_raw(x.numerator), x.denominator),
    |n, d| (n.raw(), d)
);

macro_rules! operations {
    ($word:ident, $core:ident, $reduce:ident, $cmp:ident, $($name:ident => $op:ident),*) => {
        /// Reduce to lowest terms. Zero becomes 0/1.
        #[unsafe(no_mangle)]
        pub extern "C" fn $reduce(x: $word) -> Checked<$word> {
            checked($core::ZERO, move || x.read())
        }

        /// Compare fractions. A zero denominator gives NUMKIT_ORDER_UNORDERED.
        #[unsafe(no_mangle)]
        pub extern "C" fn $cmp(x: $word, y: $word) -> Order {
            match (x.read(), y.read()) {
                (Ok(x), Ok(y)) => x.cmp(&y).into(),
                _ => Order::Unordered,
            }
        }

        $(
            /// Compute exactly and reduce before checking the component range.
            #[unsafe(no_mangle)]
            pub extern "C" fn $name(x: $word, y: $word) -> Checked<$word> {
                checked($core::ZERO, move || x.read()?.$op(y.read()?))
            }
        )*
    };
}

operations!(
    Fraction32,
    Rational32,
    numkit_rational32_reduce,
    numkit_rational32_compare,
    numkit_rational32_add => checked_add,
    numkit_rational32_sub => checked_sub,
    numkit_rational32_mul => checked_mul,
    numkit_rational32_div => checked_div,
    numkit_rational32_rem => checked_rem
);
operations!(
    Fraction64,
    Rational64,
    numkit_rational64_reduce,
    numkit_rational64_compare,
    numkit_rational64_add => checked_add,
    numkit_rational64_sub => checked_sub,
    numkit_rational64_mul => checked_mul,
    numkit_rational64_div => checked_div,
    numkit_rational64_rem => checked_rem
);
operations!(
    Fraction128,
    Rational128,
    numkit_rational128_reduce,
    numkit_rational128_compare,
    numkit_rational128_add => checked_add,
    numkit_rational128_sub => checked_sub,
    numkit_rational128_mul => checked_mul,
    numkit_rational128_div => checked_div,
    numkit_rational128_rem => checked_rem
);
operations!(
    Fraction256,
    Rational256,
    numkit_rational256_reduce,
    numkit_rational256_compare,
    numkit_rational256_add => checked_add,
    numkit_rational256_sub => checked_sub,
    numkit_rational256_mul => checked_mul,
    numkit_rational256_div => checked_div,
    numkit_rational256_rem => checked_rem
);

#[cfg(feature = "decimal")]
mod big {
    use core::{ffi::c_char, ptr};
    use std::panic::catch_unwind;

    use numkit::{BigInt, BigUint, ConversionError, Rational};

    use super::{Checked, Order, checked};
    use crate::boundary::{borrow, copy};

    /// Immutable arbitrary-precision fraction. Release each successful result
    /// once with numkit_rational_free. Errors return a null pointer.
    pub struct Fraction(Rational);

    fn own(x: Rational) -> *mut Fraction {
        Box::into_raw(Box::new(Fraction(x)))
    }

    fn parse(text: &str) -> Result<Rational, ConversionError> {
        let (n, d) = text.split_once('/').unwrap_or((text, "1"));
        let digits = |s: &str| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit());
        if !digits(n.strip_prefix('-').unwrap_or(n)) || !digits(d) {
            return Err(ConversionError::Invalid);
        }
        let n = n.parse::<BigInt>().map_err(|_| ConversionError::Invalid)?;
        let d = d.parse::<BigUint>().map_err(|_| ConversionError::Invalid)?;
        Rational::from_ratio(n, d)
    }

    /// Parse a signed decimal integer with an optional slash and unsigned denominator.
    ///
    /// # Safety
    ///
    /// text must be null or readable for len bytes.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn numkit_rational_parse(
        text: *const c_char,
        len: usize,
    ) -> Checked<*mut Fraction> {
        // SAFETY: the caller keeps the bytes readable during the call.
        let input = unsafe { borrow(text, len) };
        checked(ptr::null_mut(), move || {
            parse(input.ok_or(ConversionError::Invalid)?).map(own)
        })
    }

    /// Write the reduced numerator and denominator separated by a slash.
    /// Return the length without the terminator, or zero for a null handle.
    ///
    /// # Safety
    ///
    /// x must be null or live. buf must be null or writable for size bytes.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn numkit_rational_format(
        x: *const Fraction,
        buf: *mut c_char,
        size: usize,
    ) -> usize {
        // SAFETY: the caller holds a live reference for this call or passes null.
        let x = unsafe { x.as_ref() };
        let text = catch_unwind(|| {
            x.map(|x| format!("{}/{}", x.0.numerator(), x.0.denominator()))
        })
        .ok()
        .flatten()
        .unwrap_or_default();
        // SAFETY: the caller supplies a writable buffer separate from this text.
        unsafe { copy(text.as_bytes(), buf, size) }
    }

    /// Release an owned fraction. Null is accepted.
    ///
    /// # Safety
    ///
    /// A non-null pointer must be a live fraction with no other users.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn numkit_rational_free(x: *mut Fraction) {
        if !x.is_null() {
            // SAFETY: own returned this allocation and the caller relinquishes it.
            drop(unsafe { Box::from_raw(x) });
        }
    }

    /// Compare two fractions. Null gives NUMKIT_ORDER_UNORDERED.
    ///
    /// # Safety
    ///
    /// Each non-null pointer must be a live fraction throughout the call.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn numkit_rational_compare(
        x: *const Fraction,
        y: *const Fraction,
    ) -> Order {
        // SAFETY: the caller keeps both operands alive.
        match unsafe { (x.as_ref(), y.as_ref()) } {
            (Some(x), Some(y)) => x.0.cmp(&y.0).into(),
            _ => Order::Unordered,
        }
    }

    macro_rules! binary {
        ($name:ident, |$x:ident, $y:ident| $body:expr) => {
            /// Compute exactly and return a new owned fraction. Null operands are invalid.
            ///
            /// # Safety
            ///
            /// Each non-null pointer must be a live fraction throughout the call.
            #[unsafe(no_mangle)]
            pub unsafe extern "C" fn $name(
                x: *const Fraction,
                y: *const Fraction,
            ) -> Checked<*mut Fraction> {
                // SAFETY: the caller keeps both operands alive.
                let (x, y) = unsafe { (x.as_ref(), y.as_ref()) };
                checked(ptr::null_mut(), move || {
                    let $x = &x.ok_or(ConversionError::Invalid)?.0;
                    let $y = &y.ok_or(ConversionError::Invalid)?.0;
                    ($body).map(own)
                })
            }
        };
    }

    binary!(numkit_rational_add, |x, y| Ok::<_, ConversionError>(x + y));
    binary!(numkit_rational_sub, |x, y| Ok::<_, ConversionError>(x - y));
    binary!(numkit_rational_mul, |x, y| Ok::<_, ConversionError>(x * y));
    binary!(numkit_rational_div, |x, y| x.checked_div(y));
    binary!(numkit_rational_rem, |x, y| x.checked_rem(y));
}

#[cfg(feature = "decimal")]
pub use big::{
    Fraction, numkit_rational_add, numkit_rational_compare, numkit_rational_div,
    numkit_rational_format, numkit_rational_free, numkit_rational_mul, numkit_rational_parse,
    numkit_rational_rem, numkit_rational_sub,
};
