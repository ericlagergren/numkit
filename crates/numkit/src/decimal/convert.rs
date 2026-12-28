//! Exact conversions and database representations.

use alloc::{
    string::{String, ToString},
    vec::Vec,
};

use num_bigint::Sign;

#[cfg(has_allocator_api)]
use crate::allocator::Allocator;
use crate::{
    BigInt, BigUint, Context, ConversionError, Decimal, MAX_PRECISION, Small, coeff::fives,
};

impl Decimal {
    /// Use the same magnitude for exact TryFrom and truncating ToPrimitive.
    /// Check discarded digits before range, including for huge fractions.
    fn integer_magnitude(&self, exact: bool) -> Result<u128, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.exp >= 0 {
            let Small(n) = self.coeff else {
                return Err(ConversionError::Range);
            };
            if self.exp == 0 || n == 0 {
                return Ok(n);
            }
            if self.exp > 38 {
                return Err(ConversionError::Range);
            }
            return n
                .checked_mul(10u128.pow(self.exp as u32))
                .ok_or(ConversionError::Range);
        }
        let (words, lost) = self.coeff.binary_prefix::<2>(-self.exp);
        if exact && lost {
            return Err(ConversionError::Inexact);
        }
        words.map(crate::limbs::pair).ok_or(ConversionError::Range)
    }

    /// Apply the sign after truncation, including at i128::MIN.
    pub(crate) fn signed_integer(&self, exact: bool) -> Result<i128, ConversionError> {
        crate::fixed::signed(self.integer_magnitude(exact)?, self.neg)
    }

    /// Both signs of zero fit an unsigned destination.
    pub(crate) fn unsigned_integer(&self, exact: bool) -> Result<u128, ConversionError> {
        let n = self.integer_magnitude(exact)?;
        if self.neg && n != 0 {
            return Err(ConversionError::Range);
        }
        Ok(n)
    }
}

/// Implement primitive integer conversions that reject fractional inputs.
macro_rules! integers {
    ($method:ident; $($t:ty),*) => {
        $(
            impl From<$t> for Decimal {
                fn from(n: $t) -> Self {
                    integers!(@from $method, n)
                }
            }

            impl TryFrom<&Decimal> for $t {
                type Error = ConversionError;

                fn try_from(x: &Decimal) -> Result<Self, ConversionError> {
                    x.$method(true)?.try_into().map_err(|_| ConversionError::Range)
                }
            }
        )*
    };
    (@from signed_integer, $n:ident) => { Self::new($n as i128, 0) };
    (@from unsigned_integer, $n:ident) => { Self::raw(false, Small($n as u128), 0) };
}

integers!(signed_integer; i8, i16, i32, i64, i128, isize);
integers!(unsigned_integer; u8, u16, u32, u64, u128, usize);

impl From<BigUint> for Decimal {
    fn from(v: BigUint) -> Self {
        Self::raw(false, v.into(), 0)
    }
}

impl From<BigInt> for Decimal {
    fn from(v: BigInt) -> Self {
        let (s, m) = v.into_parts();
        Self::raw(s == Sign::Minus, m.into(), 0)
    }
}

impl From<f32> for Decimal {
    fn from(x: f32) -> Self {
        Self::from_f32(x).into_value()
    }
}

/// Converts the exact binary value into a decimal.
///
/// The binary approximation of `0.1` has a nonzero tail. To
/// represent one tenth exactly, parse the decimal literal.
///
/// ```
/// use numkit::Decimal;
///
/// let literal: Decimal = "0.1".parse()?;
/// let binary = Decimal::from(0.1_f64);
/// assert_ne!(literal, binary);
/// assert_eq!(binary.to_f64(), numkit::Conversion::Exact(0.1));
/// # Ok::<(), numkit::ParseError>(())
/// ```
impl From<f64> for Decimal {
    fn from(x: f64) -> Self {
        Self::from_f64(x).into_value()
    }
}

impl Decimal {
    /// Preserve the exact 16-bit binary value including zeros and infinities.
    /// NaNs retain only their sign and are inexact.
    pub fn from_half_bits(bits: u16, format: crate::HalfFormat) -> crate::Conversion<Self> {
        Self::from_f32(format.to_f32(bits))
    }

    /// Round once to binary16 or bfloat16 with ties to even.
    pub fn to_half_bits(&self, format: crate::HalfFormat) -> crate::Conversion<u16> {
        crate::binary::signed16(self.neg, self.binary(format.layout()))
    }

    /// Round directly to the requested 16-bit layout and compare the signed
    /// result with this decimal. NaNs have no ordering.
    pub fn to_half_bits_round(
        &self,
        format: crate::HalfFormat,
        mode: crate::Rounding,
    ) -> (u16, Option<core::cmp::Ordering>) {
        let (bits, order) = self.binary_round(format.layout(), mode);
        (crate::binary::signed16(self.neg, bits).value(), order)
    }

    /// Preserve the exact binary32 value, including signed zero and infinities.
    /// NaNs retain only their sign and are inexact.
    pub fn from_f32(x: f32) -> crate::Conversion<Self> {
        Self::from_f64(crate::binary::widen(x))
    }

    /// Preserve the exact binary64 value, including signed zero and infinities.
    /// NaNs retain only their sign and are inexact.
    pub fn from_f64(x: f64) -> crate::Conversion<Self> {
        use crate::Conversion::{Exact, Inexact};

        let neg = x.is_sign_negative();
        if x.is_nan() {
            return Inexact(Self::NAN.with_sign(neg));
        }
        if x.is_infinite() {
            return Exact(Self::INFINITY.with_sign(neg));
        }
        let (m, e) = crate::binary::finite_parts(x);
        let coeff = crate::Coeff::float_coefficient(m, e);
        Exact(Self::raw(neg, coeff, i64::from(e.min(0))))
    }

    /// Shortest decimal significand that round-trips to the same binary32
    /// bits. In particular, 0.1_f32 becomes exactly one tenth.
    ///
    /// # Errors
    /// Returns [`ConversionError::NonFinite`] for NaNs and infinities.
    pub fn from_f32_shortest(x: f32) -> Result<Self, ConversionError> {
        let (neg, coeff, exp) = crate::binary::shortest(x)?;
        Ok(Self::raw(neg, Small(coeff), exp))
    }

    /// Shortest decimal significand that round-trips to the same binary64
    /// bits. Use [`Self::from_f64`] for the exact binary value.
    ///
    /// # Errors
    /// Returns [`ConversionError::NonFinite`] for NaNs and infinities.
    pub fn from_f64_shortest(x: f64) -> Result<Self, ConversionError> {
        let (neg, coeff, exp) = crate::binary::shortest(x)?;
        Ok(Self::raw(neg, Small(coeff), exp))
    }

    /// Returns the integer part, truncating toward zero.
    ///
    /// Use `TryFrom<&Decimal>` on a primitive integer type to
    /// reject fractional inputs instead.
    ///
    /// # Errors
    ///
    /// Special values return [`ConversionError::NonFinite`].
    /// An exponent above [`MAX_PRECISION`] requires too much
    /// expansion and returns [`ConversionError::Range`].
    pub fn to_bigint(&self) -> Result<BigInt, ConversionError> {
        self.to_bigint_with_limit(MAX_PRECISION)
    }

    /// Truncate to an integer, appending at most `max_places` zeros.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values and expansions beyond the supplied budget.
    pub fn to_bigint_with_limit(&self, max_places: usize) -> Result<BigInt, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.is_zero() {
            return Ok(BigInt::ZERO);
        }
        if self.exp > max_places.min(Context::MAX_PRECISION) as i64 {
            return Err(ConversionError::Range);
        }
        let n = if self.exp < 0 {
            self.coeff.discard(-self.exp, false).0
        } else {
            self.coeff.scale(self.exp as usize)
        };
        Ok(BigInt::from_biguint(
            if self.neg { Sign::Minus } else { Sign::Plus },
            n.big(),
        ))
    }

    /// Returns a reduced exact numerator and positive denominator.
    ///
    /// The result holds a power of ten as long as the exponent asks for, up
    /// to [`MAX_PRECISION`] digits. Check the exponent of an untrusted value
    /// first.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for special values or
    /// [`ConversionError::Range`] if the required power of ten exceeds the
    /// expansion limit.
    pub fn to_ratio(&self) -> Result<(BigInt, BigUint), ConversionError> {
        self.to_ratio_with_limit(MAX_PRECISION)
    }

    /// Exact reduced ratio with a caller-selected exponent expansion budget.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values and powers of ten beyond `max_places`.
    pub fn to_ratio_with_limit(
        &self,
        max_places: usize,
    ) -> Result<(BigInt, BigUint), ConversionError> {
        if self.exp >= 0 || self.is_zero() {
            return Ok((self.to_bigint_with_limit(max_places)?, 1u8.into()));
        }
        if self.scale() > max_places.min(Context::MAX_PRECISION) as i64 {
            return Err(ConversionError::Range);
        }
        // Only twos and fives can cancel against a power of ten.
        let scale = self.scale() as u64;
        let mut n = self.coefficient();
        let twos = n.trailing_zeros().unwrap_or(0).min(scale);
        n >>= twos;
        let fives = scale - fives(&mut n, scale);
        Ok((
            BigInt::from_biguint(if self.neg { Sign::Minus } else { Sign::Plus }, n),
            num_traits::Pow::pow(BigUint::from(5u8), fives) << (scale - twos),
        ))
    }

    /// Round to the nearest binary32 value, breaking ties to even.
    /// Signed zeros and infinities are exact. NaNs, overflow and
    /// nonzero values rounded to zero are inexact.
    pub fn to_f32(&self) -> crate::Conversion<f32> {
        crate::binary::signed32(self.neg, self.binary(crate::binary::F32))
    }

    /// Round to the nearest binary64 value, breaking ties to even.
    /// Signed zeros and infinities are exact. NaNs, overflow and
    /// nonzero values rounded to zero are inexact.
    pub fn to_f64(&self) -> crate::Conversion<f64> {
        crate::binary::signed64(self.neg, self.binary(crate::binary::F64))
    }

    /// Round the magnitude directly at the target precision.
    #[inline]
    fn binary(&self, format: crate::binary::Format) -> crate::Conversion<u64> {
        if self.is_finite() {
            format.decimal(&self.coeff, self.exp)
        } else {
            format.special(self.is_nan())
        }
    }

    /// Round directly to binary32 and compare the result with this decimal.
    /// A NaN has no ordering. Signed zeros and infinities compare equal.
    /// `ZeroFiveUp` rounds inexact values to an odd binary significand.
    pub fn to_f32_round(&self, mode: crate::Rounding) -> (f32, Option<core::cmp::Ordering>) {
        let (bits, order) = self.binary_round(crate::binary::F32, mode);
        (
            crate::binary::signed32(self.is_sign_negative(), bits).value(),
            order,
        )
    }

    /// Round directly to binary64 and compare the result with this decimal.
    /// A NaN has no ordering. Signed zeros and infinities compare equal.
    /// `ZeroFiveUp` rounds inexact values to an odd binary significand.
    pub fn to_f64_round(&self, mode: crate::Rounding) -> (f64, Option<core::cmp::Ordering>) {
        let (bits, order) = self.binary_round(crate::binary::F64, mode);
        (
            crate::binary::signed64(self.is_sign_negative(), bits).value(),
            order,
        )
    }

    /// Only a finite input needs a rounding decision.
    fn binary_round(
        &self,
        format: crate::binary::Format,
        mode: crate::Rounding,
    ) -> (crate::Conversion<u64>, Option<core::cmp::Ordering>) {
        if self.is_finite() {
            let (bits, order) = format
                .decimal_cut(&self.coeff, self.exp)
                .round(self.neg, mode);
            (bits, Some(order))
        } else {
            let nan = self.is_nan();
            (
                format.special(nan),
                if nan {
                    None
                } else {
                    Some(core::cmp::Ordering::Equal)
                },
            )
        }
    }

    /// Format PostgreSQL NUMERIC text with up to 131,072 integral digits
    /// and 16,383 fractional places.
    /// Optionally rounds excess fractional places before checking for a carry.
    ///
    /// # Errors
    ///
    /// Rejects infinities and values outside the PostgreSQL digit bounds.
    /// Excess fractional digits require a rounding mode.
    pub fn postgres_text(&self, round: Option<crate::Rounding>) -> Result<String, ConversionError> {
        if self.is_nan() {
            return Ok("NaN".into());
        }
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.adjusted() >= 131072 {
            return Err(ConversionError::Range);
        }
        if self.scale() > 16383 {
            let r = round.ok_or(ConversionError::Range)?;
            let z = Context::new(147456)
                .map_err(|_| ConversionError::Range)?
                .with_rounding(r)
                .quantize(self, 16383);
            if !z.is_finite() || z.adjusted() >= 131072 {
                return Err(ConversionError::Range);
            }
            return Ok(z.to_string());
        }
        Ok(self.to_string())
    }
}

impl Context {
    /// Divides two arbitrary precision integers in this context.
    pub fn from_ratio(&mut self, n: BigInt, d: BigUint) -> Decimal {
        self.div(&Decimal::from(n), &Decimal::from(d))
    }
}

/// Decimal parts for database interchange. A single NaN form represents both
/// signaling and quiet NaNs without diagnostic digits.
#[derive(Clone, Debug)]
pub struct Parts<#[cfg(has_allocator_api)] A: Allocator = crate::allocator::Global> {
    /// 0 for finite, 1 for infinity, 2 for NaN.
    pub form: u8,
    /// Sign bit.
    pub negative: bool,
    /// Big-endian absolute coefficient.
    #[cfg(not(has_allocator_api))]
    pub coefficient: Vec<u8>,
    /// Big-endian absolute coefficient in the selected allocator.
    #[cfg(has_allocator_api)]
    pub coefficient: Vec<u8, A>,
    /// Decimal exponent.
    pub exponent: i32,
}

impl<#[cfg(has_allocator_api)] A: Allocator, #[cfg(has_allocator_api)] B: Allocator>
    PartialEq<allocated!(B, Parts)> for allocated!(A, Parts)
{
    fn eq(&self, other: &allocated!(B, Parts)) -> bool {
        self.negative == other.negative
            && self.form == other.form
            && self.exponent == other.exponent
            && self.coefficient == other.coefficient
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator> Eq for allocated!(A, Parts) {}

impl Decimal {
    /// Construct a value from its sign, form, coefficient bytes and exponent.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an unknown form.
    pub fn compose<#[cfg(has_allocator_api)] A: Allocator>(
        parts: &allocated!(A, Parts),
    ) -> Result<Self, ConversionError> {
        match parts.form {
            0 => Self::from_parts(
                parts.negative,
                BigUint::from_bytes_be(&parts.coefficient),
                i64::from(parts.exponent),
            ),
            1 => Ok(Self::INFINITY.with_sign(parts.negative)),
            2 => Ok(Self::NAN.with_sign(parts.negative)),
            _ => Err(ConversionError::Invalid),
        }
    }
}
impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Decimal) {
    /// Compose a decimal with the specified allocator.
    ///
    /// # Errors
    /// Returns the same errors as [`Decimal::compose`].
    #[cfg(has_allocator_api)]
    pub fn compose_in<B: Allocator>(
        parts: &Parts<B>,
        allocator: A,
    ) -> Result<Self, ConversionError> {
        let mut out = Self::zero_in(allocator);
        out.neg = parts.negative;
        match parts.form {
            0 => {
                out.exp = i64::from(parts.exponent);
                Decimal::check_exponent(out.exp)?;
                let words = parts.coefficient.rchunks(8).rev().map(|chunk| {
                    chunk
                        .iter()
                        .fold(0u64, |n, &byte| (n << 8) | u64::from(byte))
                });
                out.coeff = if words.len() <= 2 {
                    Small(words.fold(0u128, |n, w| (n << 64) | u128::from(w)))
                } else {
                    crate::coeff::import_words(words, out.alloc.clone())
                };
            }
            1 => out.kind = crate::Kind::Infinite,
            2 => out.kind = crate::Kind::Quiet,
            _ => return Err(ConversionError::Invalid),
        }
        Ok(out)
    }

    /// Split a value into parts, storing coefficient bytes in `allocator`.
    ///
    /// # Errors
    /// Rejects an exponent that does not fit an `i32`.
    #[cfg(has_allocator_api)]
    pub fn decompose_in<B: Allocator>(&self, allocator: B) -> Result<Parts<B>, ConversionError> {
        let exponent = self.exp.try_into().map_err(|_| ConversionError::Range)?;
        let form = self.parts_form();
        let coefficient = if !self.is_finite() {
            Vec::new_in(allocator)
        } else if let Some(n) = self.mantissa().and_then(|n| u64::try_from(n).ok()) {
            let mut out = Vec::with_capacity_in(8, allocator);
            out.extend_from_slice(&n.to_be_bytes());
            out
        } else {
            crate::coeff::export_bytes(self.coefficient_limbs().as_slice(), allocator)
        };
        Ok(Parts {
            form,
            negative: self.neg,
            coefficient,
            exponent,
        })
    }

    /// Interchange collapses signaling and quiet NaNs to one tag.
    const fn parts_form(&self) -> u8 {
        if self.is_nan() {
            2
        } else if self.is_infinite() {
            1
        } else {
            0
        }
    }

    /// Split a value into [`Parts`]. NaNs lose signaling state and payload.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the exponent does not fit an
    /// `i32`.
    pub fn decompose(&self) -> Result<Parts, ConversionError> {
        let form = self.parts_form();
        let coefficient = if self.is_finite() {
            match self.mantissa().and_then(|n| u64::try_from(n).ok()) {
                Some(n) if n != u64::MAX => n.to_be_bytes().to_vec(),
                _ => self.coeff.big().to_bytes_be(),
            }
        } else {
            Vec::new()
        };
        Ok(Parts {
            form,
            negative: self.neg,
            coefficient,
            exponent: self.exp.try_into().map_err(|_| ConversionError::Range)?,
        })
    }
}
