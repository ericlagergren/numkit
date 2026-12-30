//! A variable-length sum of finite binary64 values with bounded scratch.

#[cfg(not(has_allocator_api))]
use alloc::boxed::Box;
#[cfg(has_allocator_api)]
use alloc::vec::Vec;

use super::{ConversionError, DoubleDouble, QuadDouble};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};

/// If a nearest component has leading exponent e, its remainder is at
/// most 2^(e-53) in magnitude. The next component cannot exceed that
/// representable power. At the subnormal grid the remainder is zero.
/// This bounds the length by 1 + floor((1023 + 1074) / 53).
const WIDTH: usize = 40;

/// Fixed workspace. When the buffer fills, normalization leaves at least
/// half its slots available for further terms.
struct Buffer {
    /// Pending terms, including any earlier partial sum.
    terms: [f64; 2 * WIDTH],
    /// Number of slots in use.
    used: usize,
}

impl Buffer {
    /// Start with an empty sum.
    const fn new() -> Self {
        Self {
            terms: [0.0; 2 * WIDTH],
            used: 0,
        }
    }

    /// Append a finite term and reduce full blocks without truncation.
    fn push(&mut self, x: f64) -> Result<(), ConversionError> {
        if x == 0.0 {
            return Ok(());
        }
        if self.used == self.terms.len() {
            let compact = DoubleDouble::normalize::<WIDTH>(&mut self.terms)?;
            self.terms
                .get_mut(..WIDTH)
                .ok_or(ConversionError::Range)?
                .copy_from_slice(&compact);
            self.used = compact.iter().take_while(|&&t| t != 0.0).count();
        }
        *self
            .terms
            .get_mut(self.used)
            .ok_or(ConversionError::Range)? = x;
        self.used += 1;
        Ok(())
    }

    /// Allocate only the normalized result, retaining one zero for zero.
    fn finish<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        mut self,
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<allocated!(A, FloatExpansion), ConversionError> {
        let terms = self
            .terms
            .get_mut(..self.used)
            .ok_or(ConversionError::Range)?;
        let parts = DoubleDouble::normalize::<WIDTH>(terms)?;
        Ok(FloatExpansion::trimmed(
            &parts,
            #[cfg(has_allocator_api)]
            allocator,
        ))
    }
}

/// An exact variable-length sum of finite `f64` components.
///
/// Every component is the nearest binary64 value to the remaining exact
/// sum, with ties to even. The leading exponent drops by at least 53
/// bits between consecutive nonzero components, so the finite binary64
/// range allows at most 40 components. A zero has one component.
///
/// Operations never drop a nonzero tail. They use fixed stack workspace
/// and allocate for the returned components. Like [`DoubleDouble`], this
/// requires gradual underflow and round-to-nearest, ties-to-even.
///
/// ```
/// use numkit::{ConversionError, DoubleDouble, FloatExpansion, QuadDouble};
///
/// let d = f64::EPSILON * f64::EPSILON;
/// let x = FloatExpansion::from(DoubleDouble::two_sum(1.0, d)?);
/// let square = x.try_mul(&x)?;
/// let fourth = square.try_mul(&square)?;
/// assert_eq!(fourth.components().len(), 5);
/// assert_eq!(QuadDouble::try_from(&fourth), Err(ConversionError::Inexact));
/// let remaining = fourth.try_sub(&square)?;
/// assert_eq!(remaining.hi(), 2.0*d);
/// # Ok::<(), ConversionError>(())
/// ```
#[derive(Clone)]
#[must_use]
pub struct FloatExpansion<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Nonempty, in decreasing magnitude and without zero padding.
    #[cfg(not(has_allocator_api))]
    parts: Box<[f64]>,
    /// Normalized components in the selected allocator.
    #[cfg(has_allocator_api)]
    parts: Vec<f64, A>,
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, FloatExpansion) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("FloatExpansion")
            .field("parts", &self.parts)
            .finish()
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator, #[cfg(has_allocator_api)] B: Allocator>
    PartialEq<allocated!(B, FloatExpansion)> for allocated!(A, FloatExpansion)
{
    fn eq(&self, other: &allocated!(B, FloatExpansion)) -> bool {
        self.parts == other.parts
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, FloatExpansion) {
    /// Allocator used for the normalized components.
    #[cfg(has_allocator_api)]
    pub fn allocator(&self) -> &A {
        self.parts.allocator()
    }

    /// Exact singleton in the specified allocator.
    ///
    /// # Errors
    /// Rejects infinities and NaNs.
    #[cfg(has_allocator_api)]
    pub fn from_f64_in(x: f64, allocator: A) -> Result<Self, ConversionError> {
        Self::normalize(&[x], allocator)
    }

    /// Sum components using stack space and allocate the final expansion in `allocator`.
    ///
    /// # Errors
    /// Rejects nonfinite terms and intermediate overflow.
    #[cfg(has_allocator_api)]
    pub fn from_components_in(terms: &[f64], allocator: A) -> Result<Self, ConversionError> {
        Self::normalize(terms, allocator)
    }

    /// Copy a nonempty normalized expansion without its trailing zeros.
    fn trimmed(mut parts: &[f64], #[cfg(has_allocator_api)] allocator: A) -> Self {
        while let [rest @ .., x] = parts
            && !rest.is_empty()
            && *x == 0.0
        {
            parts = rest;
        }
        Self {
            #[cfg(not(has_allocator_api))]
            parts: Box::from(parts),
            #[cfg(has_allocator_api)]
            parts: {
                let mut out = vec_in!(parts.len(), allocator);
                out.extend_from_slice(parts);
                out
            },
        }
    }
}
impl FloatExpansion {
    /// Exact singleton, preserving signed zero.
    ///
    /// # Errors
    ///
    /// An infinity or NaN gives [`ConversionError::NonFinite`].
    pub fn from_f64(x: f64) -> Result<Self, ConversionError> {
        Self::from_components(&[x])
    }

    /// Sum a slice of possibly overlapping terms. A singleton preserves
    /// signed zero. Empty input and exact cancellation give positive zero.
    ///
    /// # Errors
    ///
    /// An infinity or NaN gives [`ConversionError::NonFinite`]. An
    /// intermediate overflow gives [`ConversionError::Range`], even
    /// if later terms would cancel it.
    pub fn from_components(terms: &[f64]) -> Result<Self, ConversionError> {
        Self::normalize(
            terms,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, FloatExpansion) {
    /// Normalize with fixed stack storage before allocating.
    fn normalize(
        terms: &[f64],
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        if let [x] = terms
            && x.is_finite()
        {
            return Ok(Self::trimmed(
                terms,
                #[cfg(has_allocator_api)]
                allocator,
            ));
        }
        if terms.iter().any(|x| !x.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        let mut buf = Buffer::new();
        for &x in terms {
            buf.push(x)?;
        }
        buf.finish(
            #[cfg(has_allocator_api)]
            allocator,
        )
    }

    /// Borrow the exact components, most significant first.
    pub const fn components(&self) -> &[f64] {
        #[cfg(has_allocator_api)]
        {
            self.parts.as_slice()
        }
        #[cfg(not(has_allocator_api))]
        {
            &self.parts
        }
    }

    /// Nearest binary64 value, breaking ties to even.
    pub fn hi(&self) -> f64 {
        self.parts.first().copied().unwrap_or(0.0)
    }

    /// Combine leading terms first to allow cancellation before adding tails.
    fn combine(&self, rhs: &Self, subtract: bool) -> Result<Self, ConversionError> {
        let sign = |x: f64| if subtract { -x } else { x };
        if self.hi() == 0.0 && rhs.hi() == 0.0 {
            return Ok(Self::trimmed(
                &[self.hi() + sign(rhs.hi())],
                #[cfg(has_allocator_api)]
                self.allocator().clone(),
            ));
        }
        let mut buf = Buffer::new();
        buf.push(self.hi())?;
        buf.push(sign(rhs.hi()))?;
        for &x in self.parts.iter().skip(1) {
            buf.push(x)?;
        }
        for &x in rhs.parts.iter().skip(1) {
            buf.push(sign(x))?;
        }
        buf.finish(
            #[cfg(has_allocator_api)]
            self.allocator().clone(),
        )
    }

    /// Add exactly, returning positive zero on cancellation and negative zero
    /// for the sum of two negative zeros.
    ///
    /// # Errors
    ///
    /// An intermediate overflow gives [`ConversionError::Range`].
    pub fn try_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.combine(rhs, false)
    }

    /// Subtract exactly, returning positive zero on cancellation and negative
    /// zero for negative zero minus positive zero.
    ///
    /// # Errors
    ///
    /// An intermediate overflow gives [`ConversionError::Range`].
    pub fn try_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.combine(rhs, true)
    }

    /// Multiply exactly. A zero product preserves its sign.
    ///
    /// # Errors
    ///
    /// Intermediate overflow gives [`ConversionError::Range`]. A component
    /// product with bits below 2⁻¹⁰⁷⁴ gives [`ConversionError::Inexact`].
    pub fn try_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
        if self.hi() == 0.0 || rhs.hi() == 0.0 {
            return Ok(Self::trimmed(
                &[self.hi() * rhs.hi()],
                #[cfg(has_allocator_api)]
                self.allocator().clone(),
            ));
        }
        let mut buf = Buffer::new();
        for &x in &self.parts {
            for &y in &rhs.parts {
                let pair = DoubleDouble::two_prod(x, y)?;
                buf.push(pair.hi())?;
                buf.push(pair.lo())?;
            }
        }
        buf.finish(
            #[cfg(has_allocator_api)]
            self.allocator().clone(),
        )
    }
}

impl From<DoubleDouble> for FloatExpansion {
    fn from(x: DoubleDouble) -> Self {
        Self::trimmed(
            &[x.hi(), x.lo()],
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl From<QuadDouble> for FloatExpansion {
    fn from(x: QuadDouble) -> Self {
        Self::trimmed(
            &x.components(),
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> TryFrom<&allocated!(A, FloatExpansion)>
    for QuadDouble
{
    type Error = ConversionError;

    /// Reject any expansion needing more than four components.
    fn try_from(x: &allocated!(A, FloatExpansion)) -> Result<Self, ConversionError> {
        let mut parts = [0.0; 4];
        parts
            .get_mut(..x.parts.len())
            .ok_or(ConversionError::Inexact)?
            .copy_from_slice(&x.parts);
        Self::from_components(parts)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> TryFrom<&allocated!(A, FloatExpansion)>
    for DoubleDouble
{
    type Error = ConversionError;

    /// Reject any expansion needing more than two components.
    fn try_from(x: &allocated!(A, FloatExpansion)) -> Result<Self, ConversionError> {
        match x.components() {
            [hi] => Self::from_f64(*hi),
            [hi, lo] => Ok(Self { hi: *hi, lo: *lo }),
            _ => Err(ConversionError::Inexact),
        }
    }
}
