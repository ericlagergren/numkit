//! Fixed decimal scale with a variable-width integer coefficient.

use core::{fmt, str::FromStr};

use num_bigint::Sign;

use super::{Fixed32, Fixed64, Fixed96, Fixed128, Fixed256};
use crate::{BigInt, Context, ConversionError, Decimal, Operand, Rounding, Status};
#[cfg(has_allocator_api)]
use crate::{DecimalAllocator, allocator::Global};

/// A signed integer of up to [`Context::MAX_PRECISION`] digits in units of `10^(-S)`.
///
/// Use [`Self::from_raw`] for an already scaled integer, or parse an exact
/// decimal value. A negative scale counts places left of the decimal point.
/// The scale is part of the type. Rescale explicitly to compare two scales.
///
/// Uses [`Decimal`]'s integer storage, with small magnitudes inline and
/// larger magnitudes in base 10¹⁹. Every value is finite, has exponent
/// `-S` and uses positive zero, so total order and hashing agree with
/// numerical equality. Use [`Self::as_decimal`] for a borrowed view.
///
/// ```
/// use numkit::{BigFixed, BigInt, Rounding};
///
/// type Cents = BigFixed<2>;
/// let raw = BigInt::from(1) << 300usize;
/// let balance = Cents::from_raw(raw.clone())?;
/// let fee = "0.025".parse::<BigFixed<3>>()?;
/// let total = balance.checked_add(&fee.checked_rescale(Rounding::HalfEven)?)?;
/// assert_eq!(total.raw(), raw + 2);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// Check the exponent and length of untrusted inputs. A short literal
/// such as `1e9999999` can require ten million coefficient digits, and
/// larger exponents expand up to [`Context::MAX_PRECISION`] as memory allows.
#[derive(Clone)]
#[must_use]
pub struct BigFixed<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator = Global>(
    #[cfg(has_allocator_api)] Decimal<A>,
    #[cfg(not(has_allocator_api))] Decimal,
);

impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> fmt::Debug
    for allocated!(A, BigFixed, S)
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("BigFixed").field(&self.0).finish()
    }
}
impl<
    const S: i16,
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
> PartialEq<allocated!(B, BigFixed, S)> for allocated!(A, BigFixed, S)
{
    fn eq(&self, rhs: &allocated!(B, BigFixed, S)) -> bool {
        self.0 == rhs.0
    }
}
impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> Eq
    for allocated!(A, BigFixed, S)
{
}
impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> PartialOrd
    for allocated!(A, BigFixed, S)
{
    fn partial_cmp(&self, rhs: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(rhs))
    }
}
impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> Ord
    for allocated!(A, BigFixed, S)
{
    fn cmp(&self, rhs: &Self) -> core::cmp::Ordering {
        self.0.total_cmp(&rhs.0)
    }
}
impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> core::hash::Hash
    for allocated!(A, BigFixed, S)
{
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.0.neg.hash(state);
        self.0.coefficient_limbs().as_slice().hash(state);
    }
}

impl<const S: i16> BigFixed<S> {
    /// Signed decimal scale.
    pub const SCALE: i16 = S;
    /// Zero at the declared scale.
    pub const ZERO: Self = Self::from_i128(0);

    /// Construct from a signed raw coefficient without allocating.
    pub const fn from_i128(coefficient: i128) -> Self {
        Self(Decimal::new(coefficient, S as i32))
    }

    /// Store an already scaled integer without rounding.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] above the coefficient digit limit.
    pub fn from_raw(coefficient: BigInt) -> Result<Self, ConversionError> {
        let mut x = Decimal::from(coefficient);
        x.exp = -i64::from(S);
        Self::store(x)
    }

    /// Construct an inline coefficient with an allocator for growth.
    #[cfg(has_allocator_api)]
    pub const fn from_i128_in<A: DecimalAllocator>(
        coefficient: i128,
        allocator: A,
    ) -> BigFixed<S, A> {
        BigFixed(Decimal::new_in(coefficient, S as i32, allocator))
    }
    /// Store a signed integer in the given allocator.
    ///
    /// # Errors
    /// Rejects coefficients exceeding the digit limit.
    #[cfg(has_allocator_api)]
    pub fn from_raw_in<A: DecimalAllocator>(
        coefficient: BigInt,
        allocator: A,
    ) -> Result<BigFixed<S, A>, ConversionError> {
        Self::from_raw(coefficient).map(|n| BigFixed(Decimal::adopt(n.0, allocator)))
    }
    /// Parse an exact fixed-scale value in the given allocator.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::parse_exact`].
    #[cfg(has_allocator_api)]
    pub fn parse_exact_in<A: DecimalAllocator>(
        s: &str,
        allocator: A,
    ) -> Result<BigFixed<S, A>, ConversionError> {
        Self::parse_exact(s).map(|n| BigFixed(Decimal::adopt(n.0, allocator)))
    }

    /// Check the storage invariant after arithmetic. An invalid result
    /// from a finite scale operation signals a coefficient limit.
    fn store(x: Decimal) -> Result<Self, ConversionError> {
        if !x.is_finite() || x.exp != -i64::from(S) || x.precision() > Context::MAX_PRECISION {
            return Err(ConversionError::Range);
        }
        if x.is_zero() {
            return Ok(Self::ZERO);
        }
        Ok(Self(x))
    }

    /// Apply one explicit scale operation and optionally require exactness.
    fn at_scale(
        mode: Option<Rounding>,
        op: impl FnOnce(&mut Context, i64) -> Decimal,
    ) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED.with_rounding(mode.unwrap_or(Rounding::Down));
        let x = Self::store(op(&mut cx, i64::from(S)))?;
        if mode.is_none() && cx.status().contains(Status::INEXACT) {
            return Err(ConversionError::Inexact);
        }
        Ok(x)
    }

    /// Quantize a finite decimal or exact product directly to this scale.
    fn fit(x: &Decimal, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if !x.is_zero()
            && i128::from(x.exp) + x.precision() as i128 + i128::from(S)
                > Context::MAX_PRECISION as i128
        {
            return Err(ConversionError::Range);
        }
        Self::at_scale(mode, |cx, scale| cx.quantize(x, scale))
    }

    /// Round a finite decimal to this scale.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite input and coefficient overflow.
    pub fn round_from(x: &Decimal, mode: Rounding) -> Result<Self, ConversionError> {
        Self::fit(x, Some(mode))
    }

    /// Parse a decimal, requiring an exact numerical fit.
    ///
    /// # Errors
    ///
    /// Rejects invalid or nonfinite input, inexact conversion and overflow.
    pub fn parse_exact(s: &str) -> Result<Self, ConversionError> {
        Self::try_from(&parse(s)?)
    }

    /// Parse a decimal and round once to this scale.
    ///
    /// # Errors
    ///
    /// Rejects invalid or nonfinite input and overflow.
    pub fn parse_round(s: &str, mode: Rounding) -> Result<Self, ConversionError> {
        Self::round_from(&parse(s)?, mode)
    }

    /// Parse exactly, requiring the original exponent and zero sign.
    ///
    /// # Errors
    ///
    /// As for [`Self::parse_exact`]. Also rejects a different quantum or negative zero.
    pub fn parse_quantum(s: &str) -> Result<Self, ConversionError> {
        let x = parse(s)?;
        let value = Self::try_from(&x)?;
        if !x.total_cmp(value.as_decimal()).is_eq() {
            return Err(ConversionError::Inexact);
        }
        Ok(value)
    }
}
impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> allocated!(A, BigFixed, S) {
    /// The allocator retained by this value.
    #[cfg(has_allocator_api)]
    pub const fn allocator(&self) -> &A {
        self.0.allocator()
    }

    /// Transfer a checked result to the left operand's allocator.
    fn retain_allocator<const OUT: i16>(&self, x: BigFixed<OUT>) -> allocated!(A, BigFixed, OUT) {
        #[cfg(has_allocator_api)]
        {
            BigFixed(Decimal::adopt(x.0, self.allocator().clone()))
        }
        #[cfg(not(has_allocator_api))]
        {
            x
        }
    }

    /// Convert the signed coefficient to a binary integer.
    pub fn raw(&self) -> BigInt {
        let x = self.as_decimal();
        BigInt::from_biguint(
            if x.neg { Sign::Minus } else { Sign::Plus },
            x.coefficient(),
        )
    }

    /// Borrow the exact value with its fixed exponent.
    pub const fn as_decimal(&self) -> &allocated!(A, Decimal) {
        &self.0
    }

    /// Change scale with one rounding at the output scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_rescale<const OUT: i16>(
        &self,
        mode: Rounding,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        BigFixed::round_from(&self.0.as_decimal(), mode).map(|x| self.retain_allocator(x))
    }

    /// Change scale without changing the numerical value.
    ///
    /// # Errors
    ///
    /// Rejects overflow and loss of nonzero digits.
    pub fn rescale_exact<const OUT: i16>(
        &self,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        BigFixed::try_from(&*self.0.as_decimal()).map(|x| self.retain_allocator(x))
    }

    /// Add two coefficients exactly at their common scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        BigFixed::store(cx.add(self.as_decimal(), rhs.as_decimal()))
            .map(|x| self.retain_allocator(x))
    }

    /// Subtract two coefficients exactly at their common scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        BigFixed::store(cx.sub(self.as_decimal(), rhs.as_decimal()))
            .map(|x| self.retain_allocator(x))
    }

    /// Form the complete product before any rounding. For nonzero factors
    /// of m and n digits, the product has at least m + n − 1 digits.
    fn product<const B: i16, const OUT: i16>(
        &self,
        rhs: &allocated!(A, BigFixed, B),
        mode: Option<Rounding>,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        let (a, b) = (self.as_decimal(), rhs.as_decimal());
        if a.is_zero() || b.is_zero() {
            return Ok(self.retain_allocator(BigFixed::ZERO));
        }
        let shift = i64::from(OUT) - i64::from(S) - i64::from(B);
        let min_digits = a.precision() as i128 + b.precision() as i128 - 1 + i128::from(shift);
        if min_digits > Context::MAX_PRECISION as i128 {
            return Err(ConversionError::Range);
        }
        let product_digits = u64::try_from(a.precision() as u128 + b.precision() as u128)
            .map_err(|_| ConversionError::Range)?;
        if !crate::coeff::fits(product_digits)
            || (min_digits > 0 && !u64::try_from(min_digits).is_ok_and(crate::coeff::fits))
        {
            return Err(ConversionError::Range);
        }
        let mut cx = Context::UNLIMITED;
        let product = cx.product(&a.as_decimal(), &b.as_decimal());
        if shift == 0 {
            return BigFixed::store(product).map(|x| self.retain_allocator(x));
        }
        BigFixed::fit(&product, mode).map(|x| self.retain_allocator(x))
    }

    /// Multiply and round once to the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow.
    pub fn checked_mul(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError> {
        self.checked_mul_to(rhs, mode)
    }

    /// Multiply at the declared scale without rounding.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow and an inexact product.
    pub fn checked_mul_exact(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.product(rhs, None)
    }

    /// Multiply at full width and round once to the chosen output scale.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow.
    pub fn checked_mul_to<const B: i16, const OUT: i16>(
        &self,
        rhs: &allocated!(A, BigFixed, B),
        mode: Rounding,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        self.product(rhs, Some(mode))
    }

    /// Divide the integer coefficients directly at the destination scale.
    fn quotient<const B: i16, const OUT: i16>(
        &self,
        rhs: &allocated!(A, BigFixed, B),
        mode: Option<Rounding>,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        let (a, b) = (self.as_decimal(), rhs.as_decimal());
        if b.is_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        BigFixed::at_scale(mode, |cx, scale| cx.div_to_scale(a, b, scale))
            .map(|x| self.retain_allocator(x))
    }

    /// Divide and round once to the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and coefficient overflow.
    pub fn checked_div(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError> {
        self.checked_div_to(rhs, mode)
    }

    /// Divide exactly at the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor, overflow and an inexact quotient.
    pub fn checked_div_exact(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.quotient(rhs, None)
    }

    /// Divide at mixed scales, rounding once to the chosen output scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and coefficient overflow.
    pub fn checked_div_to<const B: i16, const OUT: i16>(
        &self,
        rhs: &allocated!(A, BigFixed, B),
        mode: Rounding,
    ) -> Result<allocated!(A, BigFixed, OUT), ConversionError> {
        self.quotient(rhs, Some(mode))
    }
}

/// Keep the exact input until the output scale is known.
fn parse(s: &str) -> Result<Decimal, ConversionError> {
    s.parse().map_err(|_| ConversionError::Invalid)
}

impl<const S: i16> Default for BigFixed<S> {
    fn default() -> Self {
        Self::ZERO
    }
}

impl<const S: i16> TryFrom<&Decimal> for BigFixed<S> {
    type Error = ConversionError;

    fn try_from(x: &Decimal) -> Result<Self, Self::Error> {
        Self::fit(x, None)
    }
}

impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> From<allocated!(A, BigFixed, S)>
    for allocated!(A, Decimal)
{
    fn from(x: allocated!(A, BigFixed, S)) -> Self {
        x.0
    }
}

impl<const S: i16> FromStr for BigFixed<S> {
    type Err = ConversionError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse_exact(s)
    }
}

impl<const S: i16, #[cfg(has_allocator_api)] A: DecimalAllocator> fmt::Display
    for allocated!(A, BigFixed, S)
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let x = self.as_decimal();
        if f.precision().is_some() {
            return fmt::Display::fmt(x, f);
        }
        let mut digits = x.coeff.decimal_string();
        if S > 0 {
            let scale = S as usize;
            if scale >= digits.len() {
                digits = alloc::format!("0.{digits:0>scale$}");
            } else {
                digits.insert(digits.len() - scale, '.');
            }
        } else if S < 0 && !x.is_zero() {
            digits.extend(core::iter::repeat_n('0', S.unsigned_abs() as usize));
        }
        f.pad_integral(!x.neg, "", &digits)
    }
}

/// Widen any signed fixed word at its own scale. Narrow exactly to a
/// requested scale, retaining the bounded destination's range checks.
macro_rules! bridge {
    ($($t:ident),+) => {$(
        impl<const S: i16> From<$t<S>> for BigFixed<S> {
            fn from(x: $t<S>) -> Self {
                Self(Decimal::from(x))
            }
        }

        impl<const S: i16, const OUT: i16> TryFrom<&BigFixed<S>> for $t<OUT> {
            type Error = ConversionError;

            fn try_from(x: &BigFixed<S>) -> Result<Self, Self::Error> {
                Self::try_from(x.as_decimal())
            }
        }
    )+};
}

bridge!(Fixed32, Fixed64, Fixed96, Fixed128, Fixed256);
