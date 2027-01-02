//! Validated public access to the shared unsigned coefficient engine.
use alloc::vec::Vec;

use super::{BASE, Coeff, Small};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, DecimalAllocator, Global};
use crate::{
    BigUint, Context, ConversionError, Decimal, MAX_EXPONENT,
    operators::{accumulate, check, operators},
};

/// Unsigned, arbitrary-precision integer in radix 10¹⁹.
///
/// Values through `u128::MAX` are inline. Larger values own a canonical
/// little-endian word vector. Arithmetic is exact and has no context.
/// This type shares its representation and algorithms with [`Decimal`].
///
/// ```
/// use numkit::{DecimalUint, Decimal};
/// let n = DecimalUint::from_limbs_le(vec![1, 1])?;
/// let (q,r) = n.div_rem(&DecimalUint::new(10)).unwrap();
/// assert_eq!(r, DecimalUint::new(1));
/// assert_eq!(q, DecimalUint::new(1_000_000_000_000_000_000));
/// let d = Decimal::from_coefficient(false, n, -2)?;
/// assert_eq!(d.coefficient_limbs().as_slice(), &[1, 1]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[cfg_attr(not(has_allocator_api), derive(Clone))]
pub struct DecimalUint<#[cfg(has_allocator_api)] A: Allocator = Global>(
    #[cfg(not(has_allocator_api))] Coeff,
    #[cfg(has_allocator_api)] Coeff<A>,
    #[cfg(has_allocator_api)] A,
);

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, DecimalUint) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_tuple("DecimalUint").field(&self.0).finish()
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator, #[cfg(has_allocator_api)] B: Allocator>
    PartialEq<allocated!(B, DecimalUint)> for allocated!(A, DecimalUint)
{
    fn eq(&self, other: &allocated!(B, DecimalUint)) -> bool {
        self.0.compare(&other.0).is_eq()
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator> Eq for allocated!(A, DecimalUint) {}
impl<#[cfg(has_allocator_api)] A: Allocator> PartialOrd for allocated!(A, DecimalUint) {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator> Ord for allocated!(A, DecimalUint) {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.0.compare(&other.0)
    }
}
#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Clone for DecimalUint<A> {
    fn clone(&self) -> Self {
        Self(self.0.clone(), self.1.clone())
    }
    fn clone_from(&mut self, other: &Self) {
        self.0.copy_in(&other.0, &self.1);
    }
}

/// Little-endian coefficient words. Large values borrow the stored slice,
/// small values carry their digits inline. Zero has one word.
#[derive(Debug, Clone, Copy)]
pub struct CoefficientLimbs<'a>(View<'a>);

/// Only the canonical constructor can choose the inline length.
#[derive(Debug, Clone, Copy)]
enum View<'a> {
    /// Inline words and significant length.
    Inline([u64; 3], usize),
    /// Borrowed promoted coefficient.
    Borrowed(&'a [u64]),
}

impl<'a> CoefficientLimbs<'a> {
    /// Pack an inline value or borrow the entire promoted slice.
    const fn view<#[cfg(has_allocator_api)] A: Allocator>(x: &'a allocated!(A, Coeff)) -> Self {
        match x {
            Coeff::Large(w) => Self(View::Borrowed(w.as_slice())),
            Small(_) => {
                let mut buf = [0; 3];
                let n = x.words(&mut buf).len();
                Self(View::Inline(buf, n))
            }
        }
    }
    /// Access words from least to most significant without allocating.
    pub const fn as_slice(&self) -> &[u64] {
        match &self.0 {
            View::Inline(w, n) => w.split_at(*n).0,
            View::Borrowed(w) => w,
        }
    }
}

impl DecimalUint {
    /// Wrap a coefficient allocated by the global allocator.
    const fn global(n: Coeff) -> Self {
        Self(
            n,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
    /// Exclusive upper bound on a limb.
    pub const RADIX: u64 = BASE;
    /// Construct a small value without allocating.
    pub const fn new(value: u128) -> Self {
        Self::global(Small(value))
    }
    /// Whether the allocator can supply a coefficient of `digits` decimal digits.
    pub fn fits_digits(digits: u64) -> bool {
        super::fits(digits)
    }
    /// Unwrap the global coefficient representation for internal callers.
    #[cfg(not(has_allocator_api))]
    pub(crate) fn into_coeff_global(self) -> Coeff {
        self.0
    }
    /// Unwrap the global coefficient representation for internal callers.
    #[cfg(has_allocator_api)]
    pub(crate) fn into_coeff_global(self) -> Coeff<Global> {
        self.0
    }
    /// Construct from owned little-endian words. Leading zeros are ignored.
    /// The empty vector denotes zero.
    ///
    /// # Errors
    /// Rejects any word greater than or equal to the radix.
    pub fn from_limbs_le(words: Vec<u64>) -> Result<Self, ConversionError> {
        if words.iter().any(|&w| w >= BASE) {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::global(Coeff::pack(words)))
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, DecimalUint) {
    /// Construct an inline integer with a specified allocator for growth.
    #[cfg(has_allocator_api)]
    pub const fn new_in(value: u128, allocator: A) -> Self {
        Self(Small(value), allocator)
    }
    /// The allocator retained for limb storage.
    #[cfg(has_allocator_api)]
    pub const fn allocator(&self) -> &A {
        &self.1
    }
    /// Copy little-endian words into the specified allocator.
    ///
    /// # Errors
    /// Rejects limbs outside the radix.
    #[cfg(has_allocator_api)]
    pub fn from_limbs_le_in(words: &[u64], allocator: A) -> Result<Self, ConversionError> {
        if words.iter().any(|&w| w >= BASE) {
            return Err(ConversionError::Invalid);
        }
        let mut out = Vec::with_capacity_in(words.len(), allocator.clone());
        out.extend_from_slice(words);
        Ok(Self(Coeff::pack(out), allocator))
    }
    /// View the magnitude without copying a large coefficient.
    pub const fn limbs(&self) -> CoefficientLimbs<'_> {
        CoefficientLimbs::view(&self.0)
    }
    /// Move the coefficient out, allocating only for an inline value.
    pub fn into_limbs_le(self) -> allocated!(A, Vec, u64) {
        match self.0 {
            Coeff::Large(v) => v,
            x => {
                let mut buf = [0; 3];
                let words = x.words(&mut buf);
                let mut out = vec_in!(words.len(), self.1);
                out.extend_from_slice(words);
                out
            }
        }
    }
    /// True when this integer equals zero.
    pub const fn is_zero(&self) -> bool {
        matches!(self.0, Small(0))
    }
    /// Decimal length, counting zero as one digit.
    pub const fn digits(&self) -> usize {
        self.0.digits()
    }
}

impl DecimalUint {
    /// Remove up to `max_places` trailing decimal zeros and return the count removed.
    pub fn strip_zeros(&mut self, max_places: usize) -> usize {
        self.0.strip(max_places)
    }
    /// Convert a nonnegative binary32 integer exactly.
    ///
    /// # Errors
    /// Rejects nonfinite, negative or fractional values.
    pub fn from_f32(x: f32) -> Result<Self, ConversionError> {
        Self::from_f64(x.into())
    }
    /// Convert a nonnegative binary64 integer exactly.
    ///
    /// # Errors
    /// Rejects nonfinite, negative or fractional values.
    pub fn from_f64(x: f64) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if x < 0.0 {
            return Err(ConversionError::Range);
        }
        let (m, e) = crate::binary::finite_parts(x);
        if e < 0 {
            return Err(ConversionError::Inexact);
        }
        Ok(Self::global(Coeff::float_coefficient(m, e)))
    }
}
impl<#[cfg(has_allocator_api)] A: DecimalAllocator> allocated!(A, DecimalUint) {
    /// Retain the allocator for an inline result, or move a global kernel's
    /// output when compatible.
    fn result(&self, n: Coeff) -> Self {
        #[cfg(has_allocator_api)]
        {
            Decimal::adopt(Decimal::raw(false, n, 0), self.1.clone()).into_coefficient()
        }
        #[cfg(not(has_allocator_api))]
        Self::global(n)
    }

    /// Borrow ordinary operands without copying their words.
    fn ordinary(&self) -> alloc::borrow::Cow<'_, DecimalUint> {
        #[cfg(has_allocator_api)]
        {
            if let Some(x) = A::global_uint(self) {
                return alloc::borrow::Cow::Borrowed(x);
            }
            alloc::borrow::Cow::Owned(self.clone_in(Global))
        }
        #[cfg(not(has_allocator_api))]
        alloc::borrow::Cow::Borrowed(self)
    }

    /// Copy this integer into the given allocator.
    #[cfg(has_allocator_api)]
    pub fn clone_in<B: Allocator + Clone>(&self, allocator: B) -> DecimalUint<B> {
        let mut out = DecimalUint::new_in(0, allocator);
        out.0.copy_in(&self.0, &out.1);
        out
    }

    /// Round to the nearest binary32 value, breaking ties to even.
    /// Returns [`crate::Conversion::Exact`] if the integer is representable.
    pub fn to_f32(&self) -> crate::Conversion<f32> {
        crate::binary::signed32(false, crate::binary::F32.decimal(&self.ordinary().0, 0))
    }
    /// Round to the nearest binary64 value, breaking ties to even.
    /// Returns [`crate::Conversion::Exact`] if the integer is representable.
    pub fn to_f64(&self) -> crate::Conversion<f64> {
        crate::binary::signed64(false, crate::binary::F64.decimal(&self.ordinary().0, 0))
    }
    /// Align two unsigned magnitudes in the left allocator.
    fn combine(&self, b: &Self, subtract: bool) -> Self {
        if let (Small(x), Small(y)) = (&self.0, &b.0)
            && let Some(z) = if subtract {
                x.checked_sub(*y)
            } else {
                x.checked_add(*y)
            }
        {
            return Self(
                Small(z),
                #[cfg(has_allocator_api)]
                self.1.clone(),
            );
        }
        let (a, b) = (self.limbs(), b.limbs());
        let mut words = vec_in!(
            a.as_slice().len().max(b.as_slice().len()) + 1,
            self.1.clone()
        );
        words.extend_from_slice(a.as_slice());
        let (n, _) = Coeff::combine_words(&mut words, b.as_slice(), 0, subtract);
        Self(
            n,
            #[cfg(has_allocator_api)]
            self.1.clone(),
        )
    }
    /// Exact sum.
    pub fn add(&self, b: &Self) -> Self {
        self.combine(b, false)
    }
    /// Exact difference, or None on unsigned underflow.
    pub fn checked_sub(&self, b: &Self) -> Option<Self> {
        (self >= b).then(|| self.combine(b, true))
    }
    /// Exact product.
    pub fn mul(&self, b: &Self) -> Self {
        if let (Small(x), Small(y)) = (&self.0, &b.0)
            && let Some(n) = x.checked_mul(*y)
        {
            return Self(
                Small(n),
                #[cfg(has_allocator_api)]
                self.1.clone(),
            );
        }
        if matches!(self.0, Small(0)) || matches!(b.0, Small(0)) {
            return Self(
                Small(0),
                #[cfg(has_allocator_api)]
                self.1.clone(),
            );
        }
        let mut words = vec_in!(0, self.1.clone());
        #[cfg(has_allocator_api)]
        let mut scratch = crate::Scratch::new_in(&self.1).transient();
        #[cfg(not(has_allocator_api))]
        let mut scratch = crate::Scratch::new().transient();
        scratch.write_mul(&mut words, self.limbs().as_slice(), b.limbs().as_slice());
        Self(
            Coeff::pack(words),
            #[cfg(has_allocator_api)]
            self.1.clone(),
        )
    }
    /// Euclidean quotient and remainder, or None for a zero divisor.
    pub fn div_rem(&self, b: &Self) -> Option<(Self, Self)> {
        if matches!(b.0, Small(0)) {
            return None;
        }
        let (q, r) = if let (Small(x), Small(y)) = (&self.0, &b.0) {
            (Small(x / y), Small(x % y))
        } else {
            super::radix::quotient_in(
                self.limbs().as_slice(),
                b.limbs().as_slice(),
                #[cfg(has_allocator_api)]
                self.1.clone(),
            )
        };
        Some((
            Self(
                q,
                #[cfg(has_allocator_api)]
                self.1.clone(),
            ),
            Self(
                r,
                #[cfg(has_allocator_api)]
                self.1.clone(),
            ),
        ))
    }
    /// Floor square root and the remainder after subtracting its square.
    pub fn sqrt_rem(&self) -> (Self, Self) {
        let (q, r) = self.ordinary().0.sqrt_rem();
        (self.result(q), self.result(r))
    }
    /// Raise this integer to `exponent` exactly.
    pub fn pow(&self, exponent: usize) -> Self {
        self.result(self.ordinary().0.pow(exponent))
    }
    /// Multiply this integer by `10^places` exactly.
    pub fn scale10(&self, places: usize) -> Self {
        self.result(self.ordinary().0.scale(places))
    }
}

// Unsigned underflow and zero divisors panic.
operators! {
    [#[cfg(has_allocator_api)] A:DecimalAllocator] allocated!(A,DecimalUint), [];
    + |a, b| <allocated!(A,DecimalUint)>::add(a, b);
    - |a, b| check(a.checked_sub(b).ok_or(ConversionError::Range));
    * |a, b| <allocated!(A,DecimalUint)>::mul(a, b);
    / |a, b| check(a.div_rem(b).ok_or(ConversionError::DivisionByZero)).0;
    % |a, b| check(a.div_rem(b).ok_or(ConversionError::DivisionByZero)).1;
}
accumulate!([] DecimalUint, []; Self::new(0), Self::new(1));

impl From<BigUint> for DecimalUint {
    fn from(n: BigUint) -> Self {
        Self::global(n.into())
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator> From<allocated!(A, DecimalUint)> for BigUint {
    fn from(n: allocated!(A, DecimalUint)) -> Self {
        n.0.big()
    }
}

impl Decimal {
    /// Check a finite construction exponent before any conversion.
    pub(crate) const fn check_exponent(exponent: i64) -> Result<(), ConversionError> {
        if exponent.unsigned_abs() > (MAX_EXPONENT + Context::MAX_PRECISION as i64) as u64 {
            return Err(ConversionError::Range);
        }
        Ok(())
    }

    /// Check a stored exponent that may have come from a wide workspace.
    pub(crate) const fn check_wide_exponent(exponent: i64) -> Result<(), ConversionError> {
        let limit = Context::WIDE_EXPONENT + Context::MAX_PRECISION as i64;
        if exponent.unsigned_abs() > limit as u64 {
            return Err(ConversionError::Range);
        }
        Ok(())
    }

    /// Build a finite decimal with an intermediate workspace exponent in
    /// `±(2 * MAX_EXPONENT + Context::MAX_PRECISION)`.
    ///
    /// # Errors
    /// Returns [`ConversionError::Range`] for an out-of-range exponent.
    pub fn from_wide_coefficient(
        negative: bool,
        coefficient: DecimalUint,
        exponent: i64,
    ) -> Result<Self, ConversionError> {
        Self::check_wide_exponent(exponent)?;
        Ok(Self::raw(negative, coefficient.0, exponent))
    }
    /// Construct a finite decimal from borrowed base-10¹⁹ words, low word first.
    ///
    /// # Errors
    /// Rejects invalid limbs or an out-of-range exponent.
    pub fn from_decimal_limbs(
        negative: bool,
        words: &[u64],
        exponent: i64,
    ) -> Result<Self, ConversionError> {
        Self::check_exponent(exponent)?;
        let coefficient = DecimalUint::from_limbs_le(words.to_vec())?;
        Ok(Self::raw(negative, coefficient.0, exponent))
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Decimal) {
    /// Build a finite decimal, taking ownership of the coefficient.
    ///
    /// # Errors
    /// Returns [`ConversionError::Range`] for an out-of-range exponent.
    pub fn from_coefficient(
        negative: bool,
        coefficient: allocated!(A, DecimalUint),
        exponent: i64,
    ) -> Result<Self, ConversionError> {
        Decimal::check_exponent(exponent)?;
        Ok(Self {
            neg: negative,
            coeff: coefficient.0,
            exp: exponent,
            kind: crate::Kind::Finite,
            #[cfg(has_allocator_api)]
            alloc: coefficient.1,
        })
    }
    /// Construct from decimal limbs with storage in `allocator`.
    ///
    /// # Errors
    /// Rejects invalid limbs or an out-of-range exponent.
    #[cfg(has_allocator_api)]
    pub fn from_decimal_limbs_in(
        negative: bool,
        words: &[u64],
        exponent: i64,
        allocator: A,
    ) -> Result<Self, ConversionError> {
        Decimal::check_exponent(exponent)?;
        Self::from_coefficient(
            negative,
            DecimalUint::from_limbs_le_in(words, allocator)?,
            exponent,
        )
    }
    /// View the coefficient, NaN payload, or zero for infinity without allocation.
    pub const fn coefficient_limbs(&self) -> CoefficientLimbs<'_> {
        CoefficientLimbs::view(&self.coeff)
    }
    /// Move the coefficient or diagnostic payload out without converting.
    pub fn into_coefficient(self) -> allocated!(A, DecimalUint) {
        DecimalUint(
            self.coeff,
            #[cfg(has_allocator_api)]
            self.alloc,
        )
    }
}
