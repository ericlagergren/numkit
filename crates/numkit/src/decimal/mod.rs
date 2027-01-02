//! Storage and operations for the allocation-backed decimal float.
//!
//! A Decimal owns its sign, exponent and coefficient. Context owns precision,
//! rounding and accumulated conditions. Keep these separate when adding an
//! operation so the same input can be reused under different policies.
//! The arithmetic module also supplies reusable destinations. Conversion
//! and text handle exchange with other representations. Expression binds
//! ordinary operators to a scoped context.

use core::{cmp::Ordering, ops};

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{BigUint, Coeff, ConversionError, Kind, Small};

pub(crate) mod arithmetic;
pub(crate) mod context;
pub(crate) mod convert;
pub(crate) mod expression;
pub(crate) mod logical;
pub(crate) mod quad;
pub(crate) mod series;
pub(crate) mod simplified;
pub(crate) mod text;

pub use self::context::{Context, InvalidContext};

/// Maximum absolute adjusted exponent for configurable contexts.
pub const MAX_EXPONENT: i64 = 999_999_999_999_999_999;

/// Legacy precision constant still used by the sparse summation fast path.
/// For decimal contexts and [`crate::BigFixed`] coefficients use
/// [`Context::MAX_PRECISION`]. Binary contexts count bits with
/// `binary::Context::MAX_PRECISION`.
pub const MAX_PRECISION: usize = 10_000_000;

/// An arbitrary-precision decimal floating-point number.
///
/// A finite value represents `(-1)^sign × coefficient × 10^exponent`.
/// The sign is stored separately, so zero can be negative.
/// The coefficient of a NaN holds its diagnostic digits.
///
/// Numerical equality ignores trailing zeros. Use [`Self::same_quantum`]
/// to compare exponents or [`Self::total_cmp`] to order representations,
/// including NaNs.
///
/// # Untrusted input
///
/// A few characters can stand for a very long number. The operators `+`,
/// `-`, `*` and `%` and methods such as [`Self::to_bigint`] and
/// [`Self::to_ratio`] are exact, so they expand `1e9999999` to ten
/// million digits and `1e999999999999` to as many as memory holds. Check
/// [`Self::adjusted`] and [`Self::exponent`] of values from outside first,
/// or use a [`Context`], whose rounded operations follow its precision
/// instead.
///
/// ```
/// use numkit::{Context, Decimal};
///
/// let x: Decimal = "1e9999999".parse()?;
/// // The operator would return ten million digits.
/// let sum = Context::DEFAULT.add(&x, &Decimal::ONE);
/// assert_eq!(sum.precision(), 16);
/// # Ok::<(), numkit::ParseError>(())
/// ```
///
/// # Allocators
///
/// With Rust 1.100 and later, `Decimal<A>` retains its allocator even for
/// inline values. Use `Decimal::parse_in(s, &arena)` or
/// `Decimal::new_in(value, scale, &arena)`. Arithmetic operators inherit the
/// left operand's allocator. Context methods returning `Decimal` use global
/// storage. Use the corresponding `*_into` method to select the destination
/// allocator. Scratch buffers have their own allocator.
///
/// # Examples
///
/// ```
/// use numkit::Decimal;
///
/// let x: Decimal = "1.00".parse()?;
/// let y = Decimal::ONE;
/// assert_eq!(x, y);
/// assert!(!x.same_quantum(&y));
/// assert_eq!(x.mantissa(), Some(100));
/// assert_eq!(x.exponent(), -2);
/// assert_eq!(x.adjusted(), 0);
/// # Ok::<(), numkit::ParseError>(())
/// ```
#[cfg_attr(not(has_allocator_api), derive(Clone))]
#[must_use]
#[cfg_attr(feature = "diesel", derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow), diesel(sql_type = diesel::sql_types::Numeric))]
pub struct Decimal<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Magnitude of a finite value or the diagnostic digits of a NaN.
    #[cfg(not(has_allocator_api))]
    pub(crate) coeff: Coeff,
    /// Magnitude or diagnostic payload in the selected allocator.
    #[cfg(has_allocator_api)]
    pub(crate) coeff: Coeff<A>,
    /// Retained even for inline values so later promotion uses the same allocator.
    #[cfg(has_allocator_api)]
    pub(crate) alloc: A,
    /// Unbiased power of ten, zero for nonfinite values.
    pub(crate) exp: i64,
    /// Sign bit, retained even for zero and NaNs.
    pub(crate) neg: bool,
    /// Determines how to interpret the coefficient and exponent.
    pub(crate) kind: Kind,
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, Decimal) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Decimal")
            .field("coeff", &self.coeff)
            .field("exp", &self.exp)
            .field("neg", &self.neg)
            .field("kind", &self.kind)
            .finish()
    }
}

impl Default for Decimal {
    fn default() -> Self {
        Self::ZERO
    }
}

impl Decimal {
    /// Positive zero with exponent zero.
    pub const ZERO: Self = Self::raw(false, Small(0), 0);

    /// Positive one.
    pub const ONE: Self = Self::raw(false, Small(1), 0);

    /// Positive infinity.
    pub const INFINITY: Self = Self {
        kind: Kind::Infinite,
        neg: false,
        exp: 0,
        coeff: Small(0),
        #[cfg(has_allocator_api)]
        alloc: Global,
    };

    /// Negative infinity.
    pub const NEG_INFINITY: Self = Self::INFINITY.with_sign(true);

    /// Quiet NaN without diagnostic digits.
    pub const NAN: Self = Self {
        kind: Kind::Quiet,
        neg: false,
        exp: 0,
        coeff: Small(0),
        #[cfg(has_allocator_api)]
        alloc: Global,
    };

    /// Signaling NaN without diagnostic digits.
    pub const SNAN: Self = Self {
        kind: Kind::Signaling,
        neg: false,
        exp: 0,
        coeff: Small(0),
        #[cfg(has_allocator_api)]
        alloc: Global,
    };

    /// Construct a finite value from validated fields, without rounding.
    pub(crate) const fn raw(neg: bool, coeff: Coeff, exp: i64) -> Self {
        Self::from_fields(neg, coeff, exp, Kind::Finite)
    }

    /// Expand a decoded value, including infinities and NaN payloads.
    pub(crate) const fn from_fields(neg: bool, coeff: Coeff, exp: i64, kind: Kind) -> Self {
        Self {
            neg,
            coeff,
            exp,
            kind,
            #[cfg(has_allocator_api)]
            alloc: Global,
        }
    }

    /// Constructs `value × 10^(-scale)` exactly.
    ///
    /// A positive scale counts fractional places. A negative scale
    /// appends zeros to the integer part.
    ///
    /// ```
    /// use numkit::Decimal;
    ///
    /// assert_eq!(Decimal::new(1230, 2).to_string(), "12.30");
    /// assert_eq!(Decimal::new(12, -2), Decimal::from(1200));
    /// ```
    pub const fn new(value: i128, scale: i32) -> Self {
        Self::raw(value < 0, Small(value.unsigned_abs()), -(scale as i64))
    }

    /// Constructs a finite value, preserving negative zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the absolute exponent exceeds
    /// [`MAX_EXPONENT`] plus [`Context::MAX_PRECISION`].
    pub fn from_parts(
        negative: bool,
        coefficient: BigUint,
        exponent: i64,
    ) -> Result<Self, ConversionError> {
        Self::check_exponent(exponent)?;
        Ok(Self::raw(negative, coefficient.into(), exponent))
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Decimal) {
    /// Convert the unsigned coefficient or NaN payload to a binary integer.
    /// Use [`Self::coefficient_limbs`] for a view without conversion.
    pub fn coefficient(&self) -> BigUint {
        self.coeff.big()
    }

    /// Returns the inline coefficient when it fits.
    pub const fn mantissa(&self) -> Option<u128> {
        match self.coeff {
            Small(n) if self.is_finite() => Some(n),
            _ => None,
        }
    }

    /// Returns the unsigned diagnostic digits for a NaN.
    pub fn payload(&self) -> Option<BigUint> {
        self.is_nan().then(|| self.coefficient())
    }

    /// Base-ten exponent, or zero for special values.
    pub const fn exponent(&self) -> i64 {
        self.exp
    }

    /// Negative of the exponent.
    pub const fn scale(&self) -> i64 {
        -self.exp
    }

    /// Number of coefficient digits, including trailing zeros.
    pub const fn precision(&self) -> usize {
        self.coeff.digits()
    }

    /// Exponent of the most significant digit.
    pub const fn adjusted(&self) -> i64 {
        self.exp + self.precision() as i64 - 1
    }

    /// Tests the sign bit, including for zero and NaNs.
    pub const fn is_sign_negative(&self) -> bool {
        self.neg
    }

    /// Tests for a finite value.
    pub const fn is_finite(&self) -> bool {
        matches!(self.kind, Kind::Finite)
    }

    /// Tests for either infinity.
    pub const fn is_infinite(&self) -> bool {
        matches!(self.kind, Kind::Infinite)
    }

    /// Tests for either kind of NaN.
    pub const fn is_nan(&self) -> bool {
        matches!(self.kind, Kind::Quiet | Kind::Signaling)
    }

    /// Tests for a signaling NaN.
    pub const fn is_signaling(&self) -> bool {
        matches!(self.kind, Kind::Signaling)
    }

    /// Tests for either sign of zero.
    pub const fn is_zero(&self) -> bool {
        self.is_finite() && matches!(self.coeff, Small(0))
    }

    /// Tests whether the value is finite and integral.
    pub const fn is_integer(&self) -> bool {
        self.is_finite()
            && (self.exp >= 0 || self.is_zero() || self.coeff.trailing() as i64 >= -self.exp)
    }

    /// Returns the magnitude, preserving NaN signaling state.
    pub fn abs(&self) -> Self {
        self.clone().with_sign(false)
    }

    /// Returns a copy with the sign bit of `other`.
    pub fn copy_sign(&self, other: &Self) -> Self {
        self.clone().with_sign(other.neg)
    }

    /// Replaces the sign bit.
    pub const fn with_sign(mut self, negative: bool) -> Self {
        self.neg = negative;
        self
    }

    /// Checks exponent equality. All NaNs share a quantum, as do both infinities.
    pub const fn same_quantum<#[cfg(has_allocator_api)] B: Allocator + Clone>(
        &self,
        b: &allocated!(B, Decimal),
    ) -> bool {
        match self.kind {
            Kind::Finite => b.is_finite() && self.exp == b.exp,
            Kind::Infinite => b.is_infinite(),
            Kind::Quiet | Kind::Signaling => b.is_nan(),
        }
    }

    /// Compare absolute values of two non-NaN operands.
    pub(crate) fn cmp_mag<#[cfg(has_allocator_api)] B: Allocator + Clone>(
        &self,
        b: &allocated!(B, Decimal),
    ) -> Ordering {
        if self.is_infinite() || b.is_infinite() {
            return self.is_infinite().cmp(&b.is_infinite());
        }
        if self.is_zero() || b.is_zero() {
            return b.is_zero().cmp(&self.is_zero());
        }
        if self.exp == b.exp {
            return self.coeff.compare(&b.coeff);
        }
        self.adjusted().cmp(&b.adjusted()).then_with(|| {
            if self.exp > b.exp {
                self.coeff.cmp_scaled((self.exp - b.exp) as usize, &b.coeff)
            } else {
                b.coeff
                    .cmp_scaled((b.exp - self.exp) as usize, &self.coeff)
                    .reverse()
            }
        })
    }

    /// Total order, distinguishing sign, quantum, NaN kind and payload.
    pub fn total_cmp<#[cfg(has_allocator_api)] B: Allocator + Clone>(
        &self,
        b: &allocated!(B, Decimal),
    ) -> Ordering {
        if self.neg != b.neg {
            return b.neg.cmp(&self.neg);
        }
        let ord = self.total_cmp_abs(b);
        if self.neg { ord.reverse() } else { ord }
    }

    /// Total ordering of magnitudes.
    pub fn total_cmp_abs<#[cfg(has_allocator_api)] B: Allocator + Clone>(
        &self,
        b: &allocated!(B, Decimal),
    ) -> Ordering {
        match (self.is_nan(), b.is_nan()) {
            (true, true) => b.kind.cmp(&self.kind).then(self.coeff.compare(&b.coeff)),
            (false, false) => self.cmp_mag(b).then(self.exp.cmp(&b.exp)),
            (a, b) => a.cmp(&b),
        }
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone, #[cfg(has_allocator_api)] B: Allocator + Clone>
    PartialEq<allocated!(B, Decimal)> for allocated!(A, Decimal)
{
    fn eq(&self, b: &allocated!(B, Decimal)) -> bool {
        self.partial_cmp(b) == Some(Ordering::Equal)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone, #[cfg(has_allocator_api)] B: Allocator + Clone>
    PartialOrd<allocated!(B, Decimal)> for allocated!(A, Decimal)
{
    fn partial_cmp(&self, b: &allocated!(B, Decimal)) -> Option<Ordering> {
        if self.is_nan() || b.is_nan() {
            return None;
        }
        if self.neg != b.neg && !(self.is_zero() && b.is_zero()) {
            return Some(b.neg.cmp(&self.neg));
        }
        let c = self.cmp_mag(b);
        Some(if self.neg { c.reverse() } else { c })
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> ops::Neg for allocated!(A, Decimal) {
    type Output = Self;

    fn neg(mut self) -> Self {
        self.neg = !self.neg;
        self
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> ops::Neg for &allocated!(A, Decimal) {
    type Output = allocated!(A, Decimal);

    fn neg(self) -> Self::Output {
        -self.clone()
    }
}

#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Clone for Decimal<A> {
    fn clone(&self) -> Self {
        Self {
            coeff: self.coeff.clone(),
            alloc: self.alloc.clone(),
            ..*self
        }
    }
    fn clone_from(&mut self, other: &Self) {
        self.copy_value(other);
    }
}

#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Decimal<A> {
    /// Construct an exact value using `allocator` for future coefficient growth.
    pub const fn new_in(value: i128, scale: i32, allocator: A) -> Self {
        Self {
            neg: value < 0,
            coeff: Small(value.unsigned_abs()),
            exp: -(scale as i64),
            kind: Kind::Finite,
            alloc: allocator,
        }
    }
    /// Positive zero retaining the supplied allocator.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Scratch};
    /// use std::alloc::System;
    ///
    /// let values = System;
    /// let temps = System;
    /// let x = Decimal::parse_in("123456789012345678901234567890", &values).unwrap();
    /// let y = Decimal::new_in(123456789012345, 2, &values);
    /// let mut out = Decimal::zero_in(&values);
    /// let mut scratch = Scratch::new_in(&temps);
    /// let mut ctx = Context::UNLIMITED;
    /// ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
    /// assert_eq!(out, &x * &y);
    /// ```
    pub const fn zero_in(allocator: A) -> Self {
        Self::new_in(0, 0, allocator)
    }
    /// Positive one retaining the supplied allocator.
    pub const fn one_in(allocator: A) -> Self {
        Self::new_in(1, 0, allocator)
    }
    /// Construct from a binary integer with a specified coefficient allocator.
    ///
    /// # Errors
    /// Returns [`ConversionError::Range`] for an unsupported exponent.
    pub fn from_parts_in(
        negative: bool,
        coefficient: BigUint,
        exponent: i64,
        allocator: A,
    ) -> Result<Self, ConversionError> {
        Decimal::check_exponent(exponent)?;
        let coeff = if coefficient.bits() <= 128 {
            Small(
                coefficient
                    .iter_u64_digits()
                    .rev()
                    .fold(0u128, |n, w| (n << 64) | u128::from(w)),
            )
        } else {
            crate::coeff::import_words(coefficient.iter_u64_digits().rev(), allocator.clone())
        };
        Ok(Self {
            neg: negative,
            coeff,
            exp: exponent,
            kind: Kind::Finite,
            alloc: allocator,
        })
    }
    /// The allocator retained for coefficient storage, including inline values.
    pub const fn allocator(&self) -> &A {
        &self.alloc
    }
    /// Copy a value into another allocator, preserving sign, exponent and NaN payload.
    pub fn clone_in<B: Allocator + Clone>(&self, allocator: B) -> Decimal<B> {
        let mut new = Decimal::zero_in(allocator);
        new.copy_value(self);
        new
    }
    /// Assign without replacing the destination allocator.
    pub(crate) fn copy_value<B: Allocator>(&mut self, other: &Decimal<B>) {
        self.coeff.copy_in(&other.coeff, &self.alloc);
        self.exp = other.exp;
        self.neg = other.neg;
        self.kind = other.kind;
    }
}

#[cfg(has_allocator_api)]
impl<A: crate::DecimalAllocator> Decimal<A> {
    /// Move an ordinary kernel result when the allocator matches, or copy
    /// the final coefficient into allocator-owned storage.
    pub(crate) fn adopt(x: Decimal, allocator: A) -> Self {
        let mut out = Self::zero_in(allocator);
        if let Some(dst) = A::global_mut(&mut out) {
            *dst = x;
        } else {
            out.copy_value(&x);
        }
        out
    }
}
