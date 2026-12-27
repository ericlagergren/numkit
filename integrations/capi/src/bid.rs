//! Arithmetic, comparison, classification and text for the BID words.

use core::ffi::c_char;

use numkit::{
    Bid32, Bid64, Bid128, DecimalClassify, DecimalInterchange, InterchangeContext, Rounding, Status,
};

use crate::{
    abi::{Class, Order, Word32, Word64, Word128, status_bits},
    boundary::{borrow, evaluate, format, raise, store},
};

/// Define functions that round a result, for all three widths.
macro_rules! rounded {
    ($($(#[$doc:meta])* fn $operation:ident($($arg:ident),*) as $name32:ident, $name64:ident, $name128:ident;)*) => {
        $(
            $crate::bid::rounded!(@width $(#[$doc])* $name32 = $operation($($arg),*), Word32, numkit::Bid32);
            $crate::bid::rounded!(@width $(#[$doc])* $name64 = $operation($($arg),*), Word64, numkit::Bid64);
            $crate::bid::rounded!(@width $(#[$doc])* $name128 = $operation($($arg),*), Word128, numkit::Bid128);
        )*
    };
    (@width $(#[$doc:meta])* $name:ident = $operation:ident($first:ident $(, $arg:ident)*), $word:ident, $bid:ty) => {
        $(#[$doc])*
        ///
        /// # Safety
        ///
        /// `flags` must be null or point to an initialized `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(
            $first: $word,
            $($arg: $word,)*
            mode: i32,
            flags: *mut u32,
        ) -> $word {
            let (z, status) = $crate::boundary::evaluate(mode, |mode| {
                <$bid>::from($first).$operation($(<$bid>::from($arg),)* mode)
            });
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { $crate::boundary::raise(flags, status) };
            z.into()
        }
    };
}
pub(crate) use rounded;

rounded! {
    /// Compute `x + y`.
    fn add_round(x, y) as numkit_bid32_add, numkit_bid64_add, numkit_bid128_add;
    /// Compute `x - y`.
    fn sub_round(x, y) as numkit_bid32_sub, numkit_bid64_sub, numkit_bid128_sub;
    /// Compute `x * y`.
    fn mul_round(x, y) as numkit_bid32_mul, numkit_bid64_mul, numkit_bid128_mul;
    /// Compute `x / y`.
    fn div_round(x, y) as numkit_bid32_div, numkit_bid64_div, numkit_bid128_div;
    /// Compute `x * y + z` with one rounding.
    fn mul_add_round(x, y, z) as numkit_bid32_fma, numkit_bid64_fma, numkit_bid128_fma;
    /// Compute the square root of `x`.
    fn sqrt_round(x) as numkit_bid32_sqrt, numkit_bid64_sqrt, numkit_bid128_sqrt;
}

/// Quantize with one stateless call.
fn quantize<T: DecimalInterchange>(x: T, y: T, mode: Rounding) -> (T, Status) {
    let mut cx = InterchangeContext::new(mode);
    let z = cx.quantize_like(x, y);
    (z, cx.status())
}

/// Read text with one stateless call.
fn parse<T: DecimalInterchange>(text: &str, mode: Rounding) -> (T, Status) {
    let mut cx = InterchangeContext::new(mode);
    let z = cx.parse(text);
    (z, cx.status())
}

/// Compare numbers and report the conditions of the chosen predicate.
pub(crate) fn compare<T: DecimalClassify>(x: &T, y: &T, signaling: bool) -> (Order, u32) {
    let order = x.partial_cmp(y).map_or(Order::Unordered, Order::from);
    let invalid = if signaling {
        order == Order::Unordered
    } else {
        x.is_signaling() || y.is_signaling()
    };
    let flags = if invalid {
        Status::INVALID_OPERATION
    } else {
        Status::EMPTY
    };
    (order, status_bits(flags))
}

/// Name the IEEE class of a value, given whether it is subnormal.
pub(crate) fn class<T: DecimalClassify>(x: &T, subnormal: bool) -> Class {
    let negative = x.is_sign_negative();
    let pick = |below, above| if negative { below } else { above };
    if x.is_signaling() {
        Class::SignalingNan
    } else if x.is_nan() {
        Class::QuietNan
    } else if x.is_infinite() {
        pick(Class::NegativeInfinity, Class::PositiveInfinity)
    } else if x.is_zero() {
        pick(Class::NegativeZero, Class::PositiveZero)
    } else if subnormal {
        pick(Class::NegativeSubnormal, Class::PositiveSubnormal)
    } else {
        pick(Class::NegativeNormal, Class::PositiveNormal)
    }
}

/// Define the functions whose signatures differ from ordinary arithmetic.
macro_rules! width {
    (
        $word:ident, $bid:ident,
        $quantize:ident, $parse:ident, $format:ident, $compare:ident, $compare_signaling:ident,
        $total_order:ident, $class:ident, $sign:ident, $is_canonical:ident, $canonical:ident,
    ) => {
        /// Round `x` to the exponent of `y`. The coefficient of `y` is
        /// ignored. A result that needs more digits than the format has
        /// raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
        ///
        /// # Safety
        ///
        /// `flags` must be null or point to an initialized `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $quantize(
            x: $word,
            y: $word,
            mode: i32,
            flags: *mut u32,
        ) -> $word {
            let (z, status) = evaluate(mode, |mode| quantize($bid::from(x), y.into(), mode));
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { raise(flags, status) };
            z.into()
        }

        /// Read `len` bytes such as `-1.50`, `1E+3`, `Infinity` or `sNaN12`,
        /// rounding once. No terminator is needed and none may be counted.
        /// Malformed text gives a quiet NaN with
        /// `NUMKIT_STATUS_CONVERSION_SYNTAX` and
        /// `NUMKIT_STATUS_INVALID_OPERATION`. The locale has no effect.
        ///
        /// # Safety
        ///
        /// `text` must be null, which reads as empty text, or point to `len`
        /// readable bytes. `flags` must be null or point to an initialized
        /// `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $parse(
            text: *const c_char,
            len: usize,
            mode: i32,
            flags: *mut u32,
        ) -> $word {
            // SAFETY: the caller upholds the same condition on the text,
            // which is not used after this call.
            let text = unsafe { borrow(text, len) };
            // Text that is not UTF-8 is as malformed as an empty one.
            let (z, status) = evaluate::<$bid>(mode, |mode| parse(text.unwrap_or_default(), mode));
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { raise(flags, status) };
            z.into()
        }

        /// Write `x` as text with a terminating zero byte. Returns the length
        /// without the terminator. If the length is not less than `size` the
        /// text does not fit and `buf` receives an empty string, never part
        /// of a number. The text preserves the sign, the exponent and NaN
        /// diagnostics.
        ///
        /// # Safety
        ///
        /// `buf` must be null, which only queries the length, or have room for
        /// `size` bytes.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $format(x: $word, buf: *mut c_char, size: usize) -> usize {
            // SAFETY: the caller upholds the same condition on the buffer.
            unsafe { format($bid::from(x), buf, size) }
        }

        /// Compare numerical values. Returns a `numkit_order` value. Zeros
        /// are equal whatever their sign. Raises
        /// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
        ///
        /// # Safety
        ///
        /// `flags` must be null or point to an initialized `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $compare(x: $word, y: $word, flags: *mut u32) -> Order {
            let (order, status) = compare(&$bid::from(x), &$bid::from(y), false);
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { raise(flags, status) };
            order
        }

        /// Compare numerical values. Returns a `numkit_order` value. Raises
        /// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN, as IEEE 754
        /// requires of `<` and `>`.
        ///
        /// # Safety
        ///
        /// `flags` must be null or point to an initialized `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $compare_signaling(x: $word, y: $word, flags: *mut u32) -> Order {
            let (order, status) = compare(&$bid::from(x), &$bid::from(y), true);
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { raise(flags, status) };
            order
        }

        /// Compare representations by the IEEE 754 total order, which
        /// separates signed zeros, exponents and NaN diagnostics. Never
        /// returns `NUMKIT_UNORDERED`.
        #[unsafe(no_mangle)]
        pub extern "C" fn $total_order(x: $word, y: $word) -> Order {
            $bid::from(x).total_cmp(&y.into()).into()
        }

        /// Classify a value.
        #[unsafe(no_mangle)]
        pub extern "C" fn $class(x: $word) -> Class {
            let x = $bid::from(x);
            class(&x, x.is_subnormal())
        }

        /// Whether the sign bit is set, including on zeros and NaNs.
        #[unsafe(no_mangle)]
        pub extern "C" fn $sign(x: $word) -> bool {
            $bid::from(x).is_sign_negative()
        }

        /// Whether the encoding is canonical. Arithmetic returns only
        /// canonical words.
        #[unsafe(no_mangle)]
        pub extern "C" fn $is_canonical(x: $word) -> bool {
            $bid::from(x).is_canonical()
        }

        /// Replace a redundant encoding with the canonical one. A coefficient
        /// that is too large becomes zero.
        #[unsafe(no_mangle)]
        pub extern "C" fn $canonical(x: $word) -> $word {
            $bid::from(x).canonical().into()
        }
    };
}
width! {
    Word32, Bid32,
    numkit_bid32_quantize, numkit_bid32_parse, numkit_bid32_format, numkit_bid32_compare,
    numkit_bid32_compare_signaling, numkit_bid32_total_order, numkit_bid32_class,
    numkit_bid32_is_negative, numkit_bid32_is_canonical, numkit_bid32_canonical,
}
width! {
    Word64, Bid64,
    numkit_bid64_quantize, numkit_bid64_parse, numkit_bid64_format, numkit_bid64_compare,
    numkit_bid64_compare_signaling, numkit_bid64_total_order, numkit_bid64_class,
    numkit_bid64_is_negative, numkit_bid64_is_canonical, numkit_bid64_canonical,
}
width! {
    Word128, Bid128,
    numkit_bid128_quantize, numkit_bid128_parse, numkit_bid128_format, numkit_bid128_compare,
    numkit_bid128_compare_signaling, numkit_bid128_total_order, numkit_bid128_class,
    numkit_bid128_is_negative, numkit_bid128_is_canonical, numkit_bid128_canonical,
}

/// Interpret the bits of a decimal32 interchange word.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_bid32_from_bits(bits: u32) -> Word32 {
    Word32 { bits }
}

/// Return the bits of a decimal32 interchange word unchanged.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_bid32_to_bits(x: Word32) -> u32 {
    x.bits
}

/// Interpret the bits of a decimal64 interchange word.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_bid64_from_bits(bits: u64) -> Word64 {
    Word64 { bits }
}

/// Return the bits of a decimal64 interchange word unchanged.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_bid64_to_bits(x: Word64) -> u64 {
    x.bits
}

/// Interpret the bits of a decimal128 interchange word, low half first.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_bid128_from_bits(lo: u64, hi: u64) -> Word128 {
    Word128 { lo, hi }
}

/// Store the halves of a decimal128 interchange word unchanged.
///
/// # Safety
///
/// `lo` and `hi` must each be null, which skips that half, or point to a
/// writable `uint64_t`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_bid128_to_bits(x: Word128, lo: *mut u64, hi: *mut u64) {
    // SAFETY: the caller upholds the same condition on both pointers.
    unsafe {
        store(lo, x.lo);
        store(hi, x.hi);
    }
}
