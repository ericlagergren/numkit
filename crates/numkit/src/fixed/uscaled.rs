//! Unsigned coefficients with runtime decimal scales.

use core::{
    cmp::Ordering,
    fmt,
    hash::{Hash, Hasher},
    str::FromStr,
};

use super::{UFixed64, UFixed128, kernel, scaled};
use crate::{
    Conversion, ConversionError, Rounding, binary, bounded::Value, interchange::Decoded, literal,
};
#[cfg(feature = "alloc")]
use crate::{Decimal, Small};

/// An unsigned 128-bit coefficient multiplied by `10^(-scale)`.
///
/// Each value carries a signed 32-bit decimal scale. Equality, ordering
/// and hashing ignore redundant trailing zeros and the scale of zero.
/// Negative nonzero inputs are rejected before rounding. Use
/// [`Self::parse_quantum`] to reject a changed scale or loss of a zero sign.
///
/// For example, choose settlement precision after reading a quote.
/// Explicit-scale operations reject overflow at that scale.
///
/// ```
/// use numkit::{ConversionError, Rounding, UScaled128};
/// let quantity: UScaled128 = "3.125".parse()?;
/// let price: UScaled128 = "4.20".parse()?;
/// let amount = quantity.checked_mul_to(price, 2, Rounding::HalfEven)?;
/// assert_eq!(amount.to_string(), "13.12");
/// assert_eq!(amount, UScaled128::new(13120, 3));
/// # Ok::<(), ConversionError>(())
/// ```
#[derive(Clone, Copy, Default)]
pub struct UScaled128 {
    /// Native bytes avoid u128 alignment padding, as in Scaled128.
    coefficient: [u8; 16],
    /// Number of decimal places.
    scale: i32,
}

impl UScaled128 {
    /// Coarsest decimal scale.
    pub const MIN_SCALE: i32 = i32::MIN;
    /// Finest decimal scale.
    pub const MAX_SCALE: i32 = i32::MAX;
    /// Zero at scale zero.
    pub const ZERO: Self = Self::new(0, 0);
    /// Smallest representable value.
    pub const MIN: Self = Self::ZERO;
    /// Largest representable value.
    pub const MAX: Self = Self::new(u128::MAX, Self::MIN_SCALE);

    /// Store `coefficient × 10^(-scale)` without rounding.
    pub const fn new(coefficient: u128, scale: i32) -> Self {
        Self {
            coefficient: coefficient.to_ne_bytes(),
            scale,
        }
    }

    /// Unsigned coefficient, including its high bit.
    pub const fn coefficient(self) -> u128 {
        u128::from_ne_bytes(self.coefficient)
    }

    /// Decimal places. Negative values count places left of the point.
    pub const fn scale(self) -> i32 {
        self.scale
    }

    /// Exact operand for bounded conversion and comparison.
    pub(crate) const fn fields(self) -> Decoded {
        Decoded::finite(false, self.coefficient(), -(self.scale as i64))
    }

    /// Exact operand for checked arithmetic.
    const fn term(self) -> Value {
        self.fields().wide()
    }

    /// Expose the stored exponent to the quantum-preserving parser.
    pub(crate) const fn finite_value(self) -> Option<Value> {
        Some(self.term())
    }

    /// Fit at precisely the requested scale, checking sign before rounding.
    const fn at(v: Value, scale: i32, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if v.neg && !v.exact_zero() {
            return Err(ConversionError::Range);
        }
        match v.scaled(scale, mode) {
            Ok(n) => Ok(Self::new(n, scale)),
            Err(e) => Err(e),
        }
    }

    /// Prefer the given exponent. If a 39-digit coefficient exceeds
    /// u128::MAX, retry from the original value at one coarser scale.
    pub(crate) const fn fit(v: Value, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if v.exact_zero() {
            return Ok(Self::new(
                0,
                scaled::clamp_scale(-v.e, Self::MIN_SCALE, Self::MAX_SCALE),
            ));
        }
        let s = match scaled::candidate(-v.e, v.adjusted(), 39, Self::MIN_SCALE, Self::MAX_SCALE) {
            Ok(s) => s,
            Err(e) => return Err(e),
        };
        match Self::at(v, s, mode) {
            Err(ConversionError::Range) if s > Self::MIN_SCALE && !v.neg => {
                Self::at(v, s - 1, mode)
            }
            result => result,
        }
    }

    /// Supply scale zero for mathematical integers.
    pub(crate) const fn from_integer(n: Decoded) -> Result<Self, ConversionError> {
        Self::fit(n.wide(), None)
    }

    /// Round directly to the requested scale.
    ///
    /// # Errors
    ///
    /// Rejects a rounded coefficient above `u128::MAX`.
    pub const fn rescale(self, scale: i32, mode: Rounding) -> Result<Self, ConversionError> {
        Self::at(self.term(), scale, Some(mode))
    }

    /// Change scale exactly.
    ///
    /// # Errors
    ///
    /// Rejects overflow and any loss of nonzero digits.
    pub const fn rescale_exact(self, scale: i32) -> Result<Self, ConversionError> {
        Self::at(self.term(), scale, None)
    }

    /// Add exactly, preferring the finer scale and dropping only redundant zeros.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable exact sum.
    pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
        Self::fit(self.term().sum(rhs.term(), false), None)
    }

    /// Subtract exactly, preferring the finer scale.
    ///
    /// # Errors
    ///
    /// Rejects negative or unrepresentable results.
    pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
        let mut b = rhs.term();
        b.neg = true;
        Self::fit(self.term().sum(b, false), None)
    }

    /// Multiply, preferring the sum of both scales. Drop only as many
    /// digits as necessary, rounding the original product once.
    ///
    /// # Errors
    ///
    /// Rejects overflow at the coarsest scale.
    pub const fn checked_mul(self, rhs: Self, mode: Rounding) -> Result<Self, ConversionError> {
        Self::fit(Value::product(self.fields(), rhs.fields()), Some(mode))
    }

    /// Multiply exactly, preferring the sum of both scales.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable products.
    pub const fn checked_mul_exact(self, rhs: Self) -> Result<Self, ConversionError> {
        Self::fit(Value::product(self.fields(), rhs.fields()), None)
    }

    /// Multiply and round the full product directly to `scale`.
    ///
    /// # Errors
    ///
    /// Rejects overflow at the requested scale.
    pub const fn checked_mul_to(
        self,
        rhs: Self,
        scale: i32,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        Self::at(
            Value::product(self.fields(), rhs.fields()),
            scale,
            Some(mode),
        )
    }

    /// Preserve the preferred scale of exact quotients. A nonterminating
    /// quotient retains at least one guard digit for choosing its final scale.
    const fn quotient(self, rhs: Self, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if rhs.coefficient() == 0 {
            return Err(ConversionError::DivisionByZero);
        }
        if self.coefficient() == 0 {
            return Ok(Self::new(0, self.scale.saturating_sub(rhs.scale)));
        }
        Self::fit(Value::quotient(self.fields(), rhs.fields(), 39), mode)
    }

    /// Divide, preferring the scale difference. Use extra places as needed
    /// for exact results and as many as fit for repeating quotients.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and overflow.
    pub const fn checked_div(self, rhs: Self, mode: Rounding) -> Result<Self, ConversionError> {
        self.quotient(rhs, Some(mode))
    }

    /// Divide exactly, preferring the difference of the two scales.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor, inexactness and overflow.
    pub const fn checked_div_exact(self, rhs: Self) -> Result<Self, ConversionError> {
        self.quotient(rhs, None)
    }

    /// Divide and round once at the requested scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor or overflow at that scale.
    pub const fn checked_div_to(
        self,
        rhs: Self,
        scale: i32,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        Self::ratio_at(self.term(), rhs.term(), scale, mode)
    }

    /// Divide the full product by `divisor` before rounding once at `scale`.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor or overflow at the requested scale.
    pub const fn checked_mul_div_to(
        self,
        factor: Self,
        divisor: Self,
        scale: i32,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        let product = Value::product(self.fields(), factor.fields());
        Self::ratio_at(product, divisor.term(), scale, mode)
    }

    /// Narrow the already rounded integer coefficient.
    const fn ratio_at(
        n: Value,
        d: Value,
        scale: i32,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        match kernel::ratio(n, d, scale, Some(mode)) {
            Ok(v) => Self::at(v, scale, None),
            Err(e) => Err(e),
        }
    }

    /// Exact remainder of truncating division at the finer scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor.
    pub const fn checked_rem(self, rhs: Self) -> Result<Self, ConversionError> {
        match crate::traits::integer::truncating(self.term(), rhs.term()).1 {
            Ok(r) => Self::fit(r, None),
            Err(e) => Err(e),
        }
    }

    /// Round to the nearest binary32 value, breaking ties to even.
    pub const fn to_f32(&self) -> Conversion<f32> {
        let v = self.term();
        binary::signed32(false, binary::F32.bounded(v.m, v.e))
    }

    /// Round to the nearest binary64 value, breaking ties to even.
    pub const fn to_f64(&self) -> Conversion<f64> {
        let v = self.term();
        binary::signed64(false, binary::F64.bounded(v.m, v.e))
    }

    #[cfg(feature = "alloc")]
    /// Use the same scale selection for heap-backed input as for bounded values.
    fn convert(x: &Decimal, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if x.is_zero() {
            return Ok(Self::new(
                0,
                scaled::clamp_scale(x.scale(), Self::MIN_SCALE, Self::MAX_SCALE),
            ));
        }
        if x.is_sign_negative() {
            return Err(ConversionError::Range);
        }
        let scale = scaled::candidate(
            x.scale(),
            x.adjusted(),
            39,
            Self::MIN_SCALE,
            Self::MAX_SCALE,
        )?;
        let at = |s| super::rescale(x, s, mode).map(|n| Self::new(n, s));
        match at(scale) {
            Err(ConversionError::Range) if scale > Self::MIN_SCALE => at(scale - 1),
            result => result,
        }
    }

    #[cfg(feature = "alloc")]
    /// Round an arbitrary decimal directly to the finest fitting scale
    /// no finer than its preferred quantum, subject to the scale limits.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, negative nonzero values and overflow.
    pub fn round_from(x: &Decimal, mode: Rounding) -> Result<Self, ConversionError> {
        Self::convert(x, Some(mode))
    }
}

impl fmt::Debug for UScaled128 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("UScaled128")
            .field("coefficient", &self.coefficient())
            .field("scale", &self.scale)
            .finish()
    }
}

impl fmt::Display for UScaled128 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        literal::display(self.fields(), f, false)
    }
}

impl FromStr for UScaled128 {
    type Err = ConversionError;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse_exact(s)
    }
}

impl PartialEq for UScaled128 {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for UScaled128 {}

impl PartialOrd for UScaled128 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for UScaled128 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.fields().magnitude(other.fields())
    }
}

impl Hash for UScaled128 {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let mut c = self.coefficient();
        let mut s = if c == 0 { 0 } else { self.scale };
        while c != 0 && s > Self::MIN_SCALE && c.is_multiple_of(10) {
            c /= 10;
            s -= 1;
        }
        (c, s).hash(state);
    }
}

/// An i16 scale and either native coefficient fit exactly. Returning to a
/// fixed scale can lose nonzero digits or overflow the destination.
macro_rules! fixed {
    ($name:ident) => {
        impl<const S: i16> From<$name<S>> for UScaled128 {
            fn from(x: $name<S>) -> Self {
                Self::new(u128::from(x.raw()), i32::from(S))
            }
        }

        impl<const S: i16> TryFrom<UScaled128> for $name<S> {
            type Error = ConversionError;
            fn try_from(x: UScaled128) -> Result<Self, Self::Error> {
                Self::fit(x.term(), None)
            }
        }
    };
}
fixed!(UFixed64);
fixed!(UFixed128);

#[cfg(feature = "alloc")]
impl From<UScaled128> for Decimal {
    fn from(x: UScaled128) -> Self {
        Self::raw(false, Small(x.coefficient()), -i64::from(x.scale))
    }
}

#[cfg(feature = "alloc")]
impl TryFrom<&Decimal> for UScaled128 {
    type Error = ConversionError;
    fn try_from(x: &Decimal) -> Result<Self, Self::Error> {
        Self::convert(x, None)
    }
}
