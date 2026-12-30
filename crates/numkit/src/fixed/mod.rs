//! Finite decimals measured in units of `10^(-scale)`.
//!
//! # Where does the scale live?
//!
//! - [`Fixed32`], [`Fixed64`], [`Fixed96`], [`Fixed128`] and [`Fixed256`]
//!   store a signed integer. The type supplies the scale. A raw 12 means
//!   0.12 in `Fixed64<2>` and 12,000 in `Fixed64<-3>`.
//! - [`UFixed64`], [`UFixed128`] and [`UFixed256`] are unsigned prototypes with checked
//!   arithmetic and conversions. Every bit contributes to the magnitude.
//!   Use the checked methods directly. The prototypes omit arithmetic operators.
//! - [`UScaled128`] stores an unsigned coefficient with a signed runtime
//!   scale. It supports checked arithmetic with an explicit output scale.
//! - [`Numeric`] also limits the number of decimal digits. For example,
//!   `Numeric<5, 2>` can hold 999.99. Generic code over precision `P` needs
//!   the bound `(): NumericPrecision<P>`.
//! - [`Compact64`], [`Scaled96`], [`Scaled128`] and [`Scaled256`] carry a
//!   signed scale with each value. [`DotNetDecimal`] uses the four words
//!   of .NET `System.Decimal`, including a separate sign and scale 0 to 28.
//! - With `alloc`, `BigFixed<S>` keeps the scale in the type and grows
//!   its signed coefficient beyond 256 bits.
//!
//! # Keep an exact wider result
//!
//! `Fixed32` through `Fixed128` can widen before addition, subtraction
//! or multiplication. Sums and differences keep the input scale. Products
//! carry the sum of scales as an `i32`, even when it is outside `i16`.
//!
//! ```
//! use numkit::{Fixed64, Fixed96, Scaled128};
//! let price = Fixed64::<2>::from_raw(125);
//! let quantity = Fixed64::<3>::from_raw(1500);
//! let cost: Scaled128 = price.widening_mul(quantity);
//! assert_eq!((cost.coefficient(), cost.scale()), (187500, 5));
//! let total: Fixed96<2> = price.widening_add(Fixed64::MAX);
//! assert_eq!(total.raw(), i128::from(i64::MAX) + 125);
//! ```
//!
//! # Round into the destination
//!
//! Parsing requires an exact fit. Choose `parse_round` to allow rounding
//! or `parse_quantum` to require the input exponent as well. For a product
//! with different input scales, `checked_mul_to` rounds once at the scale
//! of the result.
//!
//! ```
//! use numkit::{ConversionError, Fixed64, Rounding};
//!
//! type Cents = Fixed64<2>;
//! let rate: Fixed64<4> = "0.0425".parse()?;
//! let hours: Fixed64<3> = "2.000".parse()?;
//! let cost: Cents = rate.checked_mul_to(hours, Rounding::HalfEven)?;
//! assert_eq!(cost.raw(), 8);
//! assert_eq!("0.085".parse::<Cents>(), Err(ConversionError::Inexact));
//! # Ok::<(), ConversionError>(())
//! ```
//!
//! Checked operations report overflow and zero divisors. Operators such as
//! `+` and `/=`, `Sum` and `Product` panic on those errors and round to nearest
//! even. To distribute whole units while preserving a total, see [`Fixed64::allocate_into`] and
//! [`Fixed64::allocate_evenly`].
//!
//! # Choose another result on overflow
//!
//! The `saturating_*` methods of `Fixed*` and [`Numeric`] return `MIN` or
//! `MAX` at the output scale if the rounded result does not fit. For
//! [`Numeric`] these are the decimal limits, such as ±999.99. A zero divisor
//! is still an error.
//!
//! ```
//! use numkit::{ConversionError, Numeric, Rounding, dec};
//!
//! type Price = Numeric<5, 2>;
//! let mode = Rounding::HalfEven;
//! let x = dec!(-800.00 as Price);
//! assert_eq!(x.saturating_add(x), Price::MIN);
//! assert_eq!(x.saturating_div(dec!(0.01 as Price), mode)?, Price::MIN);
//! assert_eq!(x.saturating_div(Price::ZERO, mode), Err(ConversionError::DivisionByZero));
//! # Ok::<(), ConversionError>(())
//! ```
//!
//! `Fixed*` also has `wrapping_*` and `overflowing_*` for sums, products and
//! signs. They keep the low bits of the correctly rounded coefficient, in
//! two's complement at the width of the type. The range of [`Numeric`] is
//! not a power of two, so it has neither.
//!
//! ```
//! use numkit::{Fixed32, Rounding};
//!
//! type T = Fixed32<2>;
//! assert_eq!(T::MAX.wrapping_add(T::from_raw(1)), T::MIN);
//! // 65536.00 × 65536.01 has the coefficient 2^32 × 100 + 65536.
//! let (x, y) = (T::from_raw(6_553_600), T::from_raw(6_553_601));
//! assert_eq!(x.overflowing_mul(y, Rounding::HalfEven), (T::from_raw(65_536), true));
//! ```
//!
//! # Exchange data
//!
//! Use [`ArrowDecimal`], [`ParquetDecimal`], [`PackedDecimal`],
//! [`PostgresNumeric`] or [`read_cbor_decimal`] for individual fields.
//! Supply the schema, buffers and record framing in the calling code.

use core::{cmp::Ordering, fmt, str::FromStr};

use crate::{
    ConversionError, Rounding,
    bounded::Value,
    interchange::Decoded,
    limbs::{self, Term},
    literal,
};
#[cfg(feature = "alloc")]
use crate::{Decimal, Small};

mod allocate;
pub use allocate::{AllocationWeight, EvenShares};
mod angles;
mod arrow;
pub use arrow::{ArrowDecimal, ByteOrder};
#[cfg(feature = "alloc")]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod big;
#[cfg(feature = "alloc")]
pub use big::BigFixed;
mod cbor;
pub use cbor::{read_cbor_decimal, write_cbor_decimal};
mod context;
mod dotnet;
mod dotnet_convenience;
mod exponentials;
mod fit;
mod kernel;
mod means;
mod mixed;
mod numeric;
mod operators;
mod overflow;
mod saturating;
pub use saturating::Saturating;
mod packed;
mod parquet;
pub(crate) use numeric::BinCount;
pub use numeric::{Numeric, NumericPrecision};
pub use packed::PackedDecimal;
pub use parquet::{ParquetDecimal, ParquetStorage};
mod postgres;
mod products;
mod roots;
mod scaled;
mod scaled256;
mod shifted_logs;
mod sign;
mod unsigned;
mod uscaled;
pub use uscaled::UScaled128;
mod wide;
mod widening;
#[doc(inline)]
pub use dotnet::DotNetDecimal;
use kernel::Shift;
pub(crate) use kernel::{rescaled, round_to_increment};
pub use postgres::PostgresNumeric;
pub use scaled::{Compact64, Scaled96, Scaled128};
pub use scaled256::Scaled256;
pub(crate) use scaled256::fused_sum;
pub use unsigned::{UFixed64, UFixed128, UFixed256};
pub use wide::Fixed256;

/// The magnitude of i128::MIN cannot be cast to a positive
/// i128. Recognize it before checking the positive range.
pub(crate) const fn signed(n: u128, neg: bool) -> Result<i128, ConversionError> {
    if neg && n == 1 << 127 {
        return Ok(i128::MIN);
    }
    if n > i128::MAX as u128 {
        return Err(ConversionError::Range);
    }
    let v = n as i128;
    Ok(if neg { -v } else { v })
}

#[cfg(feature = "alloc")]
/// Convert the magnitude to a scaled integer, optionally allowing rounding.
fn rescale(x: &Decimal, scale: i32, r: Option<Rounding>) -> Result<u128, ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if x.is_zero() {
        return Ok(0);
    }
    let n = x.scale() - i64::from(scale);
    if x.adjusted() + i64::from(scale) > 38 {
        return Err(ConversionError::Range);
    }
    if n <= 0 {
        return match x.coeff.scale((-n) as usize) {
            Small(v) => Ok(v),
            _ => Err(ConversionError::Range),
        };
    }
    let (q, lost, half) = x.coeff.discard(n, false);
    let Small(q) = q else {
        return Err(ConversionError::Range);
    };
    if !lost {
        return Ok(q);
    }
    let inc = r
        .ok_or(ConversionError::Inexact)?
        .increment(x.neg, (q % 10) as u8, half);
    q.checked_add(u128::from(inc)).ok_or(ConversionError::Range)
}

/// Signed 32-bit integer in units of 10^(-S).
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Hash)]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(feature = "diesel", derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow), diesel(sql_type = diesel::sql_types::Numeric))]
pub struct Fixed32<const S: i16>(i32);

/// Signed 64-bit integer in units of 10^(-S).
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Hash)]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(feature = "diesel", derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow), diesel(sql_type = diesel::sql_types::Numeric))]
pub struct Fixed64<const S: i16>(i64);

/// A signed 96-bit integer in units of `10^(-S)`.
///
/// The coefficient ranges from `-2^95` through `2^95 - 1`.
/// Storage uses three 32-bit words, least significant first.
/// [`Self::raw`] sign-extends the value to an `i128`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Hash)]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(feature = "diesel", derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow), diesel(sql_type = diesel::sql_types::Numeric))]
pub struct Fixed96<const S: i16>(pub(crate) [u32; 3]);

/// Signed 128-bit integer in units of 10^(-S).
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Hash)]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(feature = "diesel", derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow), diesel(sql_type = diesel::sql_types::Numeric))]
pub struct Fixed128<const S: i16>(i128);
const _: () = {
    assert!(size_of::<Fixed32<0>>() == 4);
    assert!(size_of::<Fixed64<0>>() == 8);
    assert!(size_of::<Fixed96<0>>() == 12);
    assert!(size_of::<Fixed128<0>>() == 16);
};

impl<const S: i16> Fixed32<S> {
    /// Smallest number at this scale.
    pub const MIN: Self = Self(i32::MIN);
    /// Largest number at this scale.
    pub const MAX: Self = Self(i32::MAX);
    /// Zero with the specified scale.
    pub const ZERO: Self = Self(0);

    /// Store `x` as the coefficient of `x × 10^(-S)` without rounding.
    /// A negative scale makes each unit worth a power of ten.
    ///
    /// ```
    /// use numkit::Fixed32;
    ///
    /// assert_eq!(Fixed32::<2>::from_raw(123).to_string(), "1.23");
    /// assert_eq!(Fixed32::<-2>::from_raw(123).to_string(), "12300");
    /// ```
    pub const fn from_raw(x: i32) -> Self {
        Self(x)
    }

    /// Scaled signed coefficient.
    pub const fn raw(self) -> i32 {
        self.0
    }

    /// Check the coefficient against the signed 32-bit range.
    pub(crate) const fn narrow(v: i128) -> Result<Self, ConversionError> {
        if v < i32::MIN as i128 || v > i32::MAX as i128 {
            Err(ConversionError::Range)
        } else {
            Ok(Self(v as i32))
        }
    }
}

impl<const S: i16> Fixed64<S> {
    /// Smallest number at this scale.
    pub const MIN: Self = Self(i64::MIN);
    /// Largest number at this scale.
    pub const MAX: Self = Self(i64::MAX);
    /// Zero with the specified scale.
    pub const ZERO: Self = Self(0);

    /// Store `x` as the coefficient of `x × 10^(-S)` without rounding.
    /// At scale two, supply the amount in cents.
    ///
    /// ```
    /// use numkit::Fixed64;
    ///
    /// let amount = Fixed64::<2>::from_raw(125);
    /// assert_eq!(amount.to_string(), "1.25");
    /// assert_eq!(amount.raw(), 125);
    /// ```
    pub const fn from_raw(x: i64) -> Self {
        Self(x)
    }

    /// Scaled signed coefficient.
    pub const fn raw(self) -> i64 {
        self.0
    }

    /// Check the coefficient against the signed 64-bit range.
    pub(crate) const fn narrow(v: i128) -> Result<Self, ConversionError> {
        if v < i64::MIN as i128 || v > i64::MAX as i128 {
            Err(ConversionError::Range)
        } else {
            Ok(Self(v as i64))
        }
    }
}

impl<const S: i16> Fixed96<S> {
    /// Smallest number at this scale.
    pub const MIN: Self = Self([0, 0, 1 << 31]);
    /// Largest number at this scale.
    pub const MAX: Self = Self([u32::MAX, u32::MAX, i32::MAX as u32]);
    /// Zero with the specified scale.
    pub const ZERO: Self = Self([0; 3]);

    /// Store `x` as the coefficient of `x × 10^(-S)` without rounding.
    /// The input is an `i128` because Rust has no signed 96-bit primitive.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] outside the signed 96-bit range.
    ///
    /// ```
    /// use numkit::{ConversionError, Fixed96};
    ///
    /// type Cents = Fixed96<2>;
    /// assert_eq!(Cents::from_raw(-125)?.raw(), -125);
    /// assert_eq!(Cents::from_raw(1_i128 << 95), Err(ConversionError::Range));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub const fn from_raw(x: i128) -> Result<Self, ConversionError> {
        if x < -(1 << 95) || x >= 1 << 95 {
            return Err(ConversionError::Range);
        }
        Ok(Self::pack(x))
    }

    /// Store a coefficient known to fit signed 96 bits, low word first.
    const fn pack(x: i128) -> Self {
        Self([x as u32, (x >> 32) as u32, (x >> 64) as u32])
    }

    /// Sign-extended scaled coefficient.
    pub const fn raw(self) -> i128 {
        // Sign-extend the high word before shifting. The two
        // low words must be zero-extended.
        self.0[0] as i128 | (self.0[1] as i128) << 32 | ((self.0[2] as i32) as i128) << 64
    }

    /// Share the signed 96-bit check with raw construction.
    pub(crate) const fn narrow(v: i128) -> Result<Self, ConversionError> {
        Self::from_raw(v)
    }
}

impl<const S: i16> Fixed128<S> {
    /// Smallest number at this scale.
    pub const MIN: Self = Self(i128::MIN);
    /// Largest number at this scale.
    pub const MAX: Self = Self(i128::MAX);
    /// Zero with the specified scale.
    pub const ZERO: Self = Self(0);

    /// Store `x` as the coefficient of `x × 10^(-S)` without rounding.
    /// The entire signed 128-bit range is available at every scale.
    ///
    /// ```
    /// use numkit::Fixed128;
    ///
    /// let tick = Fixed128::<18>::from_raw(1);
    /// assert_eq!(tick.to_string(), "0.000000000000000001");
    /// ```
    pub const fn from_raw(x: i128) -> Self {
        Self(x)
    }

    /// Scaled signed coefficient.
    pub const fn raw(self) -> i128 {
        self.0
    }

    /// Keep an already full-width signed coefficient unchanged.
    pub(crate) const fn narrow(v: i128) -> Result<Self, ConversionError> {
        Ok(Self(v))
    }
}

/// Define the arithmetic common to signed fixed scales.
macro_rules! fixed {
    ($name:ident, $n:literal) => {
        impl<const S: i16> $name<S> {
            /// Signed decimal scale. Negative scales count places left of the point.
            pub const SCALE: i16 = S;

            /// Expand the signed coefficient and its compile-time quantum.
            pub(crate) const fn fields(self) -> Decoded {
                let n = self.raw() as i128;
                Decoded::finite(n < 0, n.unsigned_abs(), -(S as i64))
            }

            /// Expand without rescaling, including the signed minimum.
            const fn mixed_term(self) -> Value {
                self.fields().wide()
            }

            /// Narrow a bounded result directly to the destination scale.
            pub(crate) const fn fit(
                v: Value,
                r: Option<Rounding>,
            ) -> Result<Self, ConversionError> {
                if let [a, b, 0, 0, 0, 0, 0, 0] = v.m.into_limbs()
                    && !v.tail
                {
                    let places = (-(S as i64)).saturating_sub(v.e);
                    return match kernel::rescaled(v.neg, [a, b], places, r) {
                        Ok(m) => match signed(kernel::join(m), v.neg) {
                            Ok(n) => Self::narrow(n),
                            Err(e) => Err(e),
                        },
                        Err(e) => Err(e),
                    };
                }
                if let (Some(mode), [a, b, c, d, 0, 0, 0, 0]) = (r, v.m.into_limbs()) {
                    let places = (-(S as i64)).saturating_sub(v.e);
                    if let Some((m, _)) =
                        kernel::narrowed(v.neg, ([a, b], [c, d]), v.tail, places, mode)
                    {
                        return match signed(limbs::pair(m), v.neg) {
                            Ok(n) => Self::narrow(n),
                            Err(e) => Err(e),
                        };
                    }
                }
                let n = match v.scaled(S as i32, r) {
                    Ok(n) => n,
                    Err(e) => return Err(e),
                };
                match signed(n, v.neg) {
                    Ok(v) => Self::narrow(v),
                    Err(e) => Err(e),
                }
            }

            /// At scale S the coefficient of the root is sqrt(raw × 10^S).
            pub(crate) const fn rounded_root(
                self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let a = self.raw() as i128;
                if a < 0 {
                    return Err(ConversionError::NonFinite);
                }
                if a == 0 {
                    return Ok(self);
                }
                let shift = const { &Shift::new(-(S as i32)) };
                match kernel::root(kernel::limbs(a), shift, mode) {
                    Some(m) => Self::close(m, false),
                    None => Self::fit(self.fields().wide().sqrt(40), Some(mode)),
                }
            }

            #[cfg(feature = "alloc")]
            /// Converts, rounding to the requested scale.
            ///
            /// # Errors
            ///
            /// Rejects nonfinite inputs and coefficients that exceed the
            /// signed range after rounding.
            pub fn round_from(x: &Decimal, mode: Rounding) -> Result<Self, ConversionError> {
                Self::narrow(signed(rescale(x, i32::from(S), Some(mode))?, x.neg)?)
            }

            /// Reverse the sign without changing the scale. The smallest
            /// coefficient has no positive counterpart.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] for the most negative coefficient.
            ///
            /// ```
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            /// assert_eq!(Cents::MIN.checked_neg(), Err(numkit::ConversionError::Range));
            /// ```
            pub const fn checked_neg(self) -> Result<Self, ConversionError> {
                match (self.raw() as i128).checked_neg() {
                    Some(n) => Self::narrow(n),
                    None => Err(ConversionError::Range),
                }
            }

            /// Sign and magnitude in two limbs, which hold any sum of products.
            const fn wide_limbs(self) -> (bool, [u64; 2]) {
                let a = self.raw() as i128;
                (a < 0, kernel::limbs(a))
            }

            /// Add another product, or subtract it, before rounding once. None if the
            /// general code has to decide the result.
            pub(crate) const fn fitted_products(
                self,
                b: Self,
                c: Self,
                d: Self,
                sub: bool,
                mode: Rounding,
            ) -> Option<Self> {
                let shift = const { &Shift::<2>::new(S as i32) };
                let ((n, a), (m, b)) = (self.wide_limbs(), b.wide_limbs());
                let p = (n != m, limbs::mul(a, b));
                let ((n, a), (m, b)) = (c.wide_limbs(), d.wide_limbs());
                let q = ((n != m) != sub, limbs::mul(a, b));
                match kernel::summed(p, q, shift, mode) {
                    Some((neg, Ok(m))) => match signed(kernel::join(m), neg) {
                        Ok(n) => match Self::narrow(n) {
                            Ok(z) => Some(z),
                            Err(_) => None,
                        },
                        Err(_) => None,
                    },
                    _ => None,
                }
            }

            /// Sign, magnitude and exponent.
            pub(crate) const fn limb_term(self) -> Term<$n> {
                let a = self.raw() as i128;
                (a < 0, kernel::limbs(a), -(S as i64))
            }

            /// Store an exact number, unless it does not fit.
            pub(crate) const fn from_limb_term((neg, m, e): Term<$n>) -> Option<Self> {
                let m = kernel::rescaled(neg, m, -(S as i64) - e, None);
                match Self::close(m, neg) {
                    Ok(z) => Some(z),
                    Err(_) => None,
                }
            }

            /// Round to a multiple of 10^places units, for a positive number
            /// of places.
            pub(crate) const fn coarsened(
                self,
                places: i64,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let a = self.raw() as i128;
                let m = kernel::coarsened::<$n>(a < 0, kernel::limbs(a), places, mode);
                Self::close(m, a < 0)
            }

            /// Move to another scale at compile time.
            pub(super) const fn moved<const OUT: i16>(
                self,
                mode: Option<Rounding>,
            ) -> Result<$name<OUT>, ConversionError> {
                let a = self.raw() as i128;
                let places = S as i64 - OUT as i64;
                let m = kernel::rescaled::<$n>(a < 0, kernel::limbs(a), places, mode);
                $name::<OUT>::close(m, a < 0)
            }

            /// Drop places of the coefficient, or append them if negative.
            pub(crate) const fn shifted(
                self,
                places: i64,
                mode: Option<Rounding>,
            ) -> Result<Self, ConversionError> {
                let a = self.raw() as i128;
                let m = kernel::rescaled::<$n>(a < 0, kernel::limbs(a), places, mode);
                Self::close(m, a < 0)
            }

            /// Add two amounts at the same scale. The sum is exact when
            /// it fits and never wraps around on overflow.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the sum exceeds the
            /// signed range.
            ///
            /// ```
            /// use numkit::{ConversionError, dec};
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            ///
            /// let cent = dec!(0.01 as Cents);
            /// assert_eq!(dec!(1.99 as Cents).checked_add(cent)?.raw(), 200);
            /// assert_eq!(Cents::MAX.checked_add(cent), Err(ConversionError::Range));
            /// # Ok::<(), ConversionError>(())
            /// ```
            pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
                match (self.raw() as i128).checked_add(rhs.raw() as i128) {
                    Some(n) => Self::narrow(n),
                    None => Err(ConversionError::Range),
                }
            }

            /// Subtract `rhs` at the common scale. Only the difference must
            /// fit, so subtracting the minimum from itself is valid.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the difference exceeds
            /// the signed range.
            ///
            /// ```
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            /// assert_eq!(Cents::MIN.checked_sub(Cents::MIN)?, Cents::ZERO);
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
                match (self.raw() as i128).checked_sub(rhs.raw() as i128) {
                    Some(n) => Self::narrow(n),
                    None => Err(ConversionError::Range),
                }
            }

            /// Check a rounded magnitude against the signed range.
            #[cfg_attr(not(debug_assertions), inline(always))]
            const fn close(
                m: Result<[u64; $n], ConversionError>,
                neg: bool,
            ) -> Result<Self, ConversionError> {
                let m = match m {
                    Ok(m) => kernel::join(m),
                    Err(e) => return Err(e),
                };
                match signed(m, neg) {
                    Ok(n) => Self::narrow(n),
                    Err(e) => Err(e),
                }
            }

            /// Multiply and round the product back to scale `S`.
            /// The full product stays in fixed-size storage until the final
            /// rounding. Use [`Self::checked_mul_to`] for a different scale.
            ///
            /// ```
            /// use numkit::{Rounding, dec};
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            ///
            /// let price = dec!(1.25 as Cents);
            /// let half = dec!(0.50 as Cents);
            /// assert_eq!(price.checked_mul(half, Rounding::HalfEven)?.raw(), 62);
            /// assert_eq!(price.checked_mul(half, Rounding::HalfUp)?.raw(), 63);
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the rounded
            /// coefficient cannot be represented.
            #[inline]
            pub const fn checked_mul(
                self,
                rhs: Self,
                r: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_mul_to(rhs, r)
            }

            /// Multiply values with scales `S` and `B` at full width.
            /// The result type selects `OUT`, so a finer result can retain
            /// digits that [`Self::checked_mul`] would have discarded.
            ///
            /// ```
            /// use numkit::{Rounding, dec};
            #[doc = concat!("use numkit::", stringify!($name), " as Fixed;")]
            ///
            /// let price = dec!(1.25 as Fixed<2>);
            /// let half = dec!(0.5 as Fixed<1>);
            /// let cost: Fixed<3> = price.checked_mul_to(half, Rounding::HalfEven)?;
            /// assert_eq!(cost.raw(), 625);
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            ///
            /// # Errors
            ///
            /// Rejects overflow of the rounded output coefficient.
            #[inline]
            pub const fn checked_mul_to<const B: i16, const OUT: i16>(
                self,
                rhs: $name<B>,
                r: Rounding,
            ) -> Result<$name<OUT>, ConversionError> {
                let (a, b) = (self.raw() as i128, rhs.raw() as i128);
                // The cut and destination bound are compile-time constants.
                // Keep the word-only and unscaled paths for small products.
                let cut = S as i32 + B as i32 - OUT as i32;
                if $n == 2 && cut > 0 && cut <= 19 {
                    let d = 10u128.pow(cut as u32);
                    if (Self::MAX.raw() as u128 + 2).checked_mul(d).is_some() {
                        return match kernel::compact_product(a, b, d, r) {
                            Ok(v) => $name::<OUT>::narrow(v),
                            Err(e) => Err(e),
                        };
                    }
                }
                let neg = (a < 0) ^ (b < 0);
                let (a, b) = (kernel::limbs(a), kernel::limbs(b));
                let shift = const { &Shift::new(S as i32 + B as i32 - OUT as i32) };
                $name::<OUT>::close(kernel::product(neg, a, b, cut, shift, r), neg)
            }

            /// Divide by `rhs` and round once to the common scale.
            /// Use [`Self::checked_div_exact`] to reject a quotient
            /// that would need rounding.
            ///
            /// ```
            /// use numkit::{ConversionError, Rounding, dec};
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            ///
            /// let dollar = dec!(1 as Cents);
            /// let three = dec!(3 as Cents);
            /// assert_eq!(dollar.checked_div(three, Rounding::Ceiling)?.raw(), 34);
            /// assert_eq!(dollar.checked_div_exact(three), Err(ConversionError::Inexact));
            /// # Ok::<(), ConversionError>(())
            /// ```
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero
            /// divisor or [`ConversionError::Range`] if the rounded
            /// coefficient cannot be represented.
            #[inline]
            pub const fn checked_div(
                self,
                rhs: Self,
                r: Rounding,
            ) -> Result<Self, ConversionError> {
                self.checked_div_to(rhs, r)
            }

            /// Divide values with scales `S` and `B`. Round directly to
            /// the output scale `OUT`, even if neither input has that scale.
            ///
            /// ```
            /// use numkit::{Rounding, dec};
            #[doc = concat!("use numkit::", stringify!($name), " as Fixed;")]
            ///
            /// let total = dec!(10 as Fixed<0>);
            /// let quantity = dec!(1.5 as Fixed<1>);
            /// let price: Fixed<2> = total.checked_div_to(quantity, Rounding::HalfEven)?;
            /// assert_eq!(price.raw(), 667);
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            ///
            /// # Errors
            ///
            /// Rejects a zero divisor and overflow of the final coefficient.
            #[inline]
            pub const fn checked_div_to<const B: i16, const OUT: i16>(
                self,
                rhs: $name<B>,
                r: Rounding,
            ) -> Result<$name<OUT>, ConversionError> {
                let (a, b) = (self.raw() as i128, rhs.raw() as i128);
                let neg = (a < 0) ^ (b < 0);
                let (a, b) = (kernel::limbs(a), kernel::limbs(b));
                let places = S as i32 - B as i32 - OUT as i32;
                let shift = const { &Shift::new(S as i32 - B as i32 - OUT as i32) };
                $name::<OUT>::close(kernel::quotient(neg, a, b, places, shift, r), neg)
            }

            /// Return the exact remainder after truncating the quotient
            /// toward zero. The remainder has the dividend's sign and
            /// can be computed even if the quotient would overflow.
            ///
            /// ```
            /// use numkit::dec;
            #[doc = concat!("type Cents = numkit::", stringify!($name), "<2>;")]
            ///
            /// let amount = dec!(-1.05 as Cents);
            /// assert_eq!(amount.checked_rem(dec!(0.25 as Cents))?.raw(), -5);
            /// # Ok::<(), numkit::ConversionError>(())
            /// ```
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero
            /// divisor.
            pub const fn checked_rem(self, rhs: Self) -> Result<Self, ConversionError> {
                let b = rhs.raw() as i128;
                if b == 0 {
                    return Err(ConversionError::DivisionByZero);
                }
                // MIN % -1 is zero even though MIN / -1 would
                // overflow. The zero divisor was checked above.
                Self::narrow((self.raw() as i128).wrapping_rem(b))
            }
        }

        #[cfg(feature = "alloc")]
        impl<const S: i16> From<$name<S>> for Decimal {
            fn from(x: $name<S>) -> Self {
                Decimal::new(i128::from(x.raw()), i32::from(S))
            }
        }

        #[cfg(feature = "alloc")]
        impl<const S: i16> TryFrom<&Decimal> for $name<S> {
            type Error = ConversionError;

            fn try_from(x: &Decimal) -> Result<Self, ConversionError> {
                Self::narrow(signed(rescale(x, i32::from(S), None)?, x.neg)?)
            }
        }

        impl<const S: i16> FromStr for $name<S> {
            type Err = ConversionError;

            fn from_str(s: &str) -> Result<Self, ConversionError> {
                Self::parse_exact(s)
            }
        }

        impl<const S: i16> fmt::Display for $name<S> {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                literal::display(self.fields(), f, true)
            }
        }

        impl<const S: i16> PartialOrd for $name<S> {
            fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
                Some(self.cmp(b))
            }
        }

        impl<const S: i16> Ord for $name<S> {
            fn cmp(&self, b: &Self) -> Ordering {
                self.raw().cmp(&b.raw())
            }
        }
    };
}

// The number of limbs in a magnitude.
fixed!(Fixed32, 1);
fixed!(Fixed64, 1);
fixed!(Fixed96, 2);
fixed!(Fixed128, 2);
