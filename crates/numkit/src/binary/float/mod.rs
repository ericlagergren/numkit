//! Arbitrary-precision dyadic values and explicitly rounded arithmetic.
//!
//! [`Float`] implements [`crate::Math`]. Its elementary and special
//! functions use [`Context::DEFAULT`] unless called through an explicit
//! context. The transcendental functions share guarded fixed-point kernels
//! with [`crate::Decimal`]. They do not guarantee correct rounding for
//! every input. See [`crate::FloatContext`] for generic calculations.
//!
//! ```
//! use numkit::{Term, binary::{Context, Float}};
//!
//! let mut cx = Context::new(160)?;
//! let ones = core::iter::repeat_n(Term { a: Float::ONE, b: Float::ONE }, 240);
//! let phi = cx.wallis(ones).unwrap();
//! assert_eq!(phi, cx.lentz(core::iter::repeat_n(
//!     Term { a: Float::ONE, b: Float::ONE }, 240
//! )).unwrap());
//! assert_eq!(cx.gamma(&Float::from(5)), Float::from(24));
//! # Ok::<(), numkit::InvalidContext>(())
//! ```

use core::{cmp::Ordering, ops::Neg};

use crate::{BigInt, BigUint, ConversionError, Kind, MAX_EXPONENT, MAX_PRECISION};

mod arithmetic;
mod context;
mod convert;
mod math;
mod reduction;
mod scalar;
mod spacing;
mod text;

pub use context::Context;

/// An arbitrary-precision binary floating-point value.
///
/// Finite values represent `(-1)^sign × significand × 2^exponent`.
/// Nonzero significands are odd. Zero retains its sign. NaNs are unordered
/// and carry no payload. Precision and exponent limits for arithmetic live
/// in a [`Context`], independently of the operands.
///
/// Addition, subtraction, multiplication and remainder use
/// [`Context::UNLIMITED`]. Division uses [`Context::DEFAULT`] (53 bits).
/// For large exponent gaps use a finite context to bound the size of sums.
///
/// [`FromStr`](core::str::FromStr) accepts exact decimal and hexadecimal
/// values. Use [`Context::parse`] to round a fraction such as 0.1.
///
/// ```
/// use numkit::{binary::{Context, Float}, Status};
///
/// let mut cx = Context::new(200)?;
/// let third = cx.div(&Float::ONE, &Float::from(3));
/// assert_eq!(third.precision(), 200);
/// assert!(cx.clear_status().contains(Status::INEXACT));
/// assert_eq!(cx.mul(&third, &Float::from(3)), Float::ONE);
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
#[derive(Clone, Debug)]
#[must_use]
pub struct Float {
    /// Unsigned finite significand, zero for special values.
    sig: BigUint,
    /// Power of two, zero for zero and special values.
    exp: i64,
    /// Sign bit, independent of the magnitude.
    neg: bool,
    /// Finite, infinite or NaN.
    kind: Kind,
}

/// Read high words with the leading one at bit 63. Only one adjacent
/// word is needed to fill the low bits. A nonzero significand is odd,
/// so any remaining suffix after a shared prefix is strictly positive.
fn aligned_words(x: &BigUint) -> impl Iterator<Item = u64> {
    let shift = (64 - x.bits() % 64) % 64;
    let mut words = x.iter_u64_digits().rev().peekable();
    core::iter::from_fn(move || {
        let hi = words.next()?;
        if shift == 0 {
            return Some(hi);
        }
        let lo = words.peek().copied().unwrap_or(0);
        Some((hi << shift) | (lo >> (64 - shift)))
    })
}

impl Float {
    /// Positive zero.
    pub const ZERO: Self = Self {
        sig: BigUint::ZERO,
        exp: 0,
        neg: false,
        kind: Kind::Finite,
    };
    /// Positive one.
    pub const ONE: Self = Self {
        sig: BigUint::ONE,
        ..Self::ZERO
    };
    /// Positive infinity.
    pub const INFINITY: Self = Self {
        kind: Kind::Infinite,
        ..Self::ZERO
    };
    /// Quiet NaN.
    pub const NAN: Self = Self {
        kind: Kind::Quiet,
        ..Self::ZERO
    };
    /// Signaling NaN.
    pub const SNAN: Self = Self {
        kind: Kind::Signaling,
        ..Self::ZERO
    };

    /// Construct a finite value without rounding, removing trailing zero bits.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the supplied exponent exceeds
    /// ±([`MAX_EXPONENT`] + [`MAX_PRECISION`]) or the normalized significand
    /// exceeds [`MAX_PRECISION`] bits.
    pub fn from_parts(
        negative: bool,
        significand: BigUint,
        exponent: i64,
    ) -> Result<Self, ConversionError> {
        let bound = MAX_EXPONENT + MAX_PRECISION as i64;
        if exponent.unsigned_abs() > bound as u64 {
            return Err(ConversionError::Range);
        }
        let x = Self::finite(negative, significand, exponent);
        if x.precision() > MAX_PRECISION || x.exp > bound {
            return Err(ConversionError::Range);
        }
        Ok(x)
    }

    /// Normalize a finite result whose exponent is already in working range.
    fn finite(neg: bool, mut sig: BigUint, exp: i64) -> Self {
        let Some(zeros) = sig.trailing_zeros() else {
            return Self::ZERO.with_sign(neg);
        };
        sig >>= zeros;
        Self {
            sig,
            exp: exp + zeros as i64,
            neg,
            kind: Kind::Finite,
        }
    }

    /// The unsigned significand, zero for special values.
    pub const fn significand(&self) -> &BigUint {
        &self.sig
    }

    /// Exponent of the least significant bit, zero for zero and special values.
    pub const fn exponent(&self) -> i64 {
        self.exp
    }

    /// Number of significant bits, zero for zero and special values.
    pub fn precision(&self) -> usize {
        self.sig.bits() as usize
    }

    /// Exponent of the leading bit, zero for zero and special values.
    pub fn adjusted(&self) -> i64 {
        self.exp + self.sig.bits().saturating_sub(1) as i64
    }

    /// Whether the sign bit is set, including for zeros and NaNs.
    pub const fn is_sign_negative(&self) -> bool {
        self.neg
    }

    /// Whether this value is finite.
    pub const fn is_finite(&self) -> bool {
        matches!(self.kind, Kind::Finite)
    }

    /// Whether this value is infinite.
    pub const fn is_infinite(&self) -> bool {
        matches!(self.kind, Kind::Infinite)
    }

    /// Whether this is a quiet or signaling NaN.
    pub const fn is_nan(&self) -> bool {
        matches!(self.kind, Kind::Quiet | Kind::Signaling)
    }

    /// Whether this is a signaling NaN.
    pub const fn is_signaling(&self) -> bool {
        matches!(self.kind, Kind::Signaling)
    }

    /// Whether this is either signed zero.
    pub fn is_zero(&self) -> bool {
        self.is_finite() && self.sig == BigUint::ZERO
    }

    /// Replace the sign bit.
    pub const fn with_sign(mut self, negative: bool) -> Self {
        self.neg = negative;
        self
    }

    /// Clear the sign bit.
    pub fn abs(&self) -> Self {
        self.clone().with_sign(false)
    }

    /// Compare magnitudes after excluding NaNs. Only align overlapping values.
    pub(crate) fn cmp_abs(&self, rhs: &Self) -> Ordering {
        self.kind
            .cmp(&rhs.kind)
            .then_with(|| rhs.is_zero().cmp(&self.is_zero()))
            .then_with(|| self.adjusted().cmp(&rhs.adjusted()))
            .then_with(|| {
                if self.exp == rhs.exp {
                    self.sig.cmp(&rhs.sig)
                } else {
                    aligned_words(&self.sig).cmp(aligned_words(&rhs.sig))
                }
            })
    }
}

impl Default for Float {
    fn default() -> Self {
        Self::ZERO
    }
}

impl PartialEq for Float {
    fn eq(&self, rhs: &Self) -> bool {
        !self.is_nan()
            && self.kind == rhs.kind
            && self.exp == rhs.exp
            && self.sig == rhs.sig
            && (self.neg == rhs.neg || self.is_zero())
    }
}

impl PartialOrd for Float {
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        if self.is_nan() || rhs.is_nan() {
            None
        } else if self.is_zero() && rhs.is_zero() {
            Some(Ordering::Equal)
        } else if self.neg != rhs.neg {
            Some(rhs.neg.cmp(&self.neg))
        } else if self.neg {
            Some(rhs.cmp_abs(self))
        } else {
            Some(self.cmp_abs(rhs))
        }
    }
}

impl Neg for Float {
    type Output = Self;

    fn neg(mut self) -> Self {
        self.neg = !self.neg;
        self
    }
}

impl Neg for &Float {
    type Output = Float;

    fn neg(self) -> Float {
        self.clone().with_sign(!self.neg)
    }
}

impl From<BigInt> for Float {
    fn from(n: BigInt) -> Self {
        let (sign, mag) = n.into_parts();
        Self::finite(sign == num_bigint::Sign::Minus, mag, 0)
    }
}

impl From<BigUint> for Float {
    fn from(n: BigUint) -> Self {
        Self::finite(false, n, 0)
    }
}

/// Exact conversions from primitive integers.
macro_rules! integers {
    ($($t:ty),*) => {$(
        impl TryFrom<&Float> for $t {
            type Error = ConversionError;
            fn try_from(x:&Float)->Result<Self,ConversionError>{
                if !x.is_finite() {return Err(ConversionError::NonFinite);}
                if !x.is_integer() {return Err(ConversionError::Inexact);}
                if x.adjusted() >= i64::from(Self::BITS) {return Err(ConversionError::Range);}
                x.to_bigint()?.try_into().map_err(|_|ConversionError::Range)
            }
        }
        impl From<$t> for Float {
            fn from(n: $t) -> Self {
                BigInt::from(n).into()
            }
        }
    )*};
}
integers!(
    i8, i16, i32, i64, i128, isize, u8, u16, u32, u64, u128, usize
);
