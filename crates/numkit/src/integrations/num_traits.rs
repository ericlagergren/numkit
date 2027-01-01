//! Identities, bounds, signs, arithmetic and primitive conversions. A
//! method without an error channel behaves like the operators of its type:
//! BID, DPD and `Decimal` return IEEE results, and the finite types panic on
//! overflow in every build profile.
//!
//! `Fixed*` and `Numeric` have a zero at every scale but no `One`. Their
//! scale can rule out one, and a constant that fails for some parameters is
//! worse than a missing trait. That also leaves out `Num` and `Signed`.

mod arithmetic;
mod constants;
mod rational;

use ::num_traits::{
    Bounded, ConstOne, ConstZero, FromPrimitive, MulAdd, Num, One, Signed, ToPrimitive, Zero,
    float::TotalOrder,
};

#[cfg(feature = "apd")]
use crate::Decimal;
#[cfg(feature = "apb")]
use crate::binary::Float;
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Classify, Compact64, Convert, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Kind, Numeric,
    NumericPrecision, ParseError, Rounding, Scaled96, Scaled128, Scaled256, bounded::Value,
    interchange::Decoded,
};

/// Supply identities for generic floating-point algorithms.
macro_rules! floating {
    ($t:ty) => {
        impl Zero for $t {
            fn zero() -> Self {
                Self::ZERO
            }

            fn is_zero(&self) -> bool {
                Classify::is_zero(self)
            }
        }

        impl One for $t {
            fn one() -> Self {
                Self::ONE
            }
        }

        impl ConstZero for $t {
            const ZERO: Self = Self::ZERO;
        }

        impl ConstOne for $t {
            const ONE: Self = Self::ONE;
        }

        impl Num for $t {
            type FromStrRadixErr = ParseError;

            /// Only decimal literals are supported.
            fn from_str_radix(s: &str, radix: u32) -> Result<Self, ParseError> {
                if radix == 10 {
                    s.parse()
                } else {
                    Err(ParseError)
                }
            }
        }

        /// Signs behave as for `f64`, so both zeros and NaNs have one.
        impl Signed for $t {
            fn abs(&self) -> Self {
                self.clone().with_sign(false)
            }

            fn abs_sub(&self, other: &Self) -> Self {
                if self <= other {
                    Self::ZERO
                } else {
                    self - other
                }
            }

            fn signum(&self) -> Self {
                if self.is_nan() {
                    self.clone()
                } else {
                    Self::ONE.with_sign(self.is_sign_negative())
                }
            }

            fn is_positive(&self) -> bool {
                !self.is_sign_negative()
            }

            fn is_negative(&self) -> bool {
                self.is_sign_negative()
            }
        }
    };
}

#[cfg(feature = "apd")]
impl<#[cfg(has_allocator_api)] A: crate::allocator::Allocator + Clone> TotalOrder
    for allocated!(A, Decimal)
{
    fn total_cmp(&self, other: &Self) -> core::cmp::Ordering {
        Self::total_cmp(self, other)
    }
}

/// Word formats also have finite bounds.
macro_rules! ieee {
    ($t:ty) => {
        floating!($t);
        impl TotalOrder for $t {
            fn total_cmp(&self, other: &Self) -> core::cmp::Ordering {
                Self::total_cmp(self, other)
            }
        }

        impl MulAdd for $t {
            type Output = Self;
            fn mul_add(self, b: Self, c: Self) -> Self {
                self.mul_add(b, c)
            }
        }

        impl Bounded for $t {
            fn min_value() -> Self {
                Self::MIN
            }

            fn max_value() -> Self {
                Self::MAX
            }
        }
    };
}

ieee!(Bid32);
ieee!(Bid64);
ieee!(Bid96);
ieee!(Bid128);
ieee!(Bid256);
ieee!(Dpd32);
ieee!(Dpd64);
ieee!(Dpd96);
ieee!(Dpd128);
ieee!(Dpd256);

#[cfg(feature = "apd")]
floating!(Decimal);
#[cfg(feature = "apb")]
floating!(Float);

#[cfg(feature = "apb")]
impl MulAdd for Float {
    type Output = Self;
    fn mul_add(self, b: Self, c: Self) -> Self {
        let mut cx = crate::binary::Context::UNLIMITED;
        cx.fma(&self, &b, &c)
    }
}

#[cfg(feature = "apb")]
impl ToPrimitive for Float {
    fn to_i64(&self) -> Option<i64> {
        self.to_i128()?.try_into().ok()
    }
    fn to_u64(&self) -> Option<u64> {
        self.to_u128()?.try_into().ok()
    }
    fn to_i128(&self) -> Option<i128> {
        if self.adjusted() >= 128 {
            return None;
        }
        self.to_bigint().ok()?.to_i128()
    }
    fn to_u128(&self) -> Option<u128> {
        if self.adjusted() >= 128 {
            return None;
        }
        self.to_bigint().ok()?.to_u128()
    }
    fn to_f32(&self) -> Option<f32> {
        Some(self.to_f32().value())
    }
    fn to_f64(&self) -> Option<f64> {
        Some(self.to_f64().value())
    }
}

#[cfg(feature = "apd")]
impl MulAdd for Decimal {
    type Output = Self;
    fn mul_add(self, b: Self, c: Self) -> Self {
        let mut ctx = crate::Context::UNLIMITED;
        ctx.fma(&self, &b, &c)
    }
}

/// All finite formats have zero and a largest positive and negative value.
macro_rules! bounds {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $s: i16),+>)? Bounded for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn min_value() -> Self {
                Self::MIN
            }

            fn max_value() -> Self {
                Self::MAX
            }
        }

        impl$(<$(const $s: i16),+>)? Zero for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn zero() -> Self {
                Self::ZERO
            }

            fn is_zero(&self) -> bool {
                Classify::is_zero(self)
            }
        }

        impl$(<$(const $s: i16),+>)? ConstZero for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            const ZERO: Self = Self::ZERO;
        }
    };
}

bounds!(Fixed32<S>);
bounds!(Fixed64<S>);
bounds!(Fixed96<S>);
bounds!(Fixed128<S>);
bounds!(Fixed256<S>);
bounds!(Numeric<P,S> where P);
bounds!(Scaled96);
bounds!(Scaled128);
bounds!(Compact64);
bounds!(Scaled256);
bounds!(DotNetDecimal);

/// Every type with a runtime scale stores one at scale zero.
macro_rules! unit {
    ($t:ident, $one:expr) => {
        impl One for $t {
            fn one() -> Self {
                <Self as ConstOne>::ONE
            }
        }

        impl ConstOne for $t {
            const ONE: Self = $one;
        }
    };
}

unit!(Compact64, Self::pack(1, 0));
unit!(Scaled96, Self::pack(1, 0));
unit!(Scaled128, Self::new(1, 0));
unit!(Scaled256, Self::from_i128(1, 0));
unit!(DotNetDecimal, Self::ONE);

/// Discard any fraction, as `as` does for `f64`.
fn truncate(kind: Kind, v: Value) -> Option<(bool, u128)> {
    if kind != Kind::Finite {
        return None;
    }
    let m = v.scaled(0, Some(Rounding::Down)).ok()?;
    Some((v.neg && m != 0, m))
}

/// Read both parts of a decoded number.
const fn decoded(x: Decoded) -> (Kind, Value) {
    (x.kind, x.wide())
}

/// Conversions out of a type never fail for a finite value that fits.
macro_rules! to_primitive {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $parts:expr) => {
        impl$(<$(const $s: i16),+>)? ToPrimitive for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn to_i64(&self) -> Option<i64> {
                self.to_i128()?.try_into().ok()
            }

            fn to_u64(&self) -> Option<u64> {
                self.to_u128()?.try_into().ok()
            }

            fn to_i128(&self) -> Option<i128> {
                let (kind, v) = $parts(self.fields());
                let (neg, m) = truncate(kind, v)?;
                crate::fixed::signed(m, neg).ok()
            }

            fn to_u128(&self) -> Option<u128> {
                let (kind, v) = $parts(self.fields());
                let (neg, m) = truncate(kind, v)?;
                (!neg).then_some(m)
            }

            fn to_f32(&self) -> Option<f32> {
                Some(Self::to_f32(self).value())
            }

            fn to_f64(&self) -> Option<f64> {
                Some(Self::to_f64(self).value())
            }
        }
    };
}

/// Round like `f32`, including integers beyond the precision.
macro_rules! ieee_primitive {
    ($t:ident, $parts:expr) => {
        to_primitive!($t, $parts);

        impl FromPrimitive for $t {
            fn from_i64(n: i64) -> Option<Self> {
                Self::from_i128(n.into())
            }

            fn from_u64(n: u64) -> Option<Self> {
                Self::from_i128(n.into())
            }

            fn from_i128(n: i128) -> Option<Self> {
                Self::try_from_rounded(&Scaled128::new(n, 0), Rounding::HalfEven).ok()
            }

            fn from_u128(n: u128) -> Option<Self> {
                let n = Scaled256::new([n as u64, (n >> 64) as u64, 0, 0], 0);
                Self::try_from_rounded(&n, Rounding::HalfEven).ok()
            }

            fn from_f32(x: f32) -> Option<Self> {
                Some(Self::from_f32(x).value())
            }

            fn from_f64(x: f64) -> Option<Self> {
                Some(Self::from_f64(x).value())
            }
        }
    };
}

/// Integers have to be exact. Binary fractions round to the scale, because
/// hardly any of them would be.
macro_rules! fixed_primitive {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $parts:expr) => {
        to_primitive!($t$(<$($s),+>)? $(where $prec)?, $parts);

        impl$(<$(const $s: i16),+>)? FromPrimitive for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn from_i64(n: i64) -> Option<Self> {
                n.try_into().ok()
            }

            fn from_u64(n: u64) -> Option<Self> {
                n.try_into().ok()
            }

            fn from_i128(n: i128) -> Option<Self> {
                n.try_into().ok()
            }

            fn from_u128(n: u128) -> Option<Self> {
                n.try_into().ok()
            }

            fn from_f32(x: f32) -> Option<Self> {
                Self::from_f32(x).ok().map(crate::Conversion::value)
            }

            fn from_f64(x: f64) -> Option<Self> {
                Self::from_f64(x).ok().map(crate::Conversion::value)
            }
        }
    };
}

ieee_primitive!(Bid32, decoded);
ieee_primitive!(Bid64, decoded);
ieee_primitive!(Bid96, decoded);
ieee_primitive!(Bid128, decoded);
ieee_primitive!(Bid256, |x: crate::interchange::Fields| (x.kind, x.wide()));
ieee_primitive!(Dpd32, decoded);
ieee_primitive!(Dpd64, decoded);
ieee_primitive!(Dpd96, decoded);
ieee_primitive!(Dpd128, decoded);
ieee_primitive!(Dpd256, |x: crate::interchange::Fields| (x.kind, x.wide()));
fixed_primitive!(Fixed32<S>, decoded);
fixed_primitive!(Fixed64<S>, decoded);
fixed_primitive!(Fixed96<S>, decoded);
fixed_primitive!(Fixed128<S>, decoded);
fixed_primitive!(Fixed256<S>, |v| (Kind::Finite, v));
fixed_primitive!(Numeric<P, S> where P, |v| (Kind::Finite, v));
fixed_primitive!(Scaled96, decoded);
fixed_primitive!(Scaled128, decoded);
fixed_primitive!(Scaled256, |v| (Kind::Finite, v));
fixed_primitive!(Compact64, decoded);
fixed_primitive!(DotNetDecimal, decoded);

#[cfg(feature = "apd")]
impl ToPrimitive for Decimal {
    fn to_i64(&self) -> Option<i64> {
        self.to_i128()?.try_into().ok()
    }

    fn to_u64(&self) -> Option<u64> {
        self.to_u128()?.try_into().ok()
    }

    fn to_i128(&self) -> Option<i128> {
        self.signed_integer(false).ok()
    }

    fn to_u128(&self) -> Option<u128> {
        self.unsigned_integer(false).ok()
    }

    fn to_f32(&self) -> Option<f32> {
        Some(Self::to_f32(self).value())
    }

    /// The inherent method of the same name also reports exactness.
    fn to_f64(&self) -> Option<f64> {
        Some(Self::to_f64(self).value())
    }
}

/// Every finite input is exact.
#[cfg(feature = "apd")]
macro_rules! exact_inputs {
    ($ty:ty) => {
        impl FromPrimitive for $ty {
            fn from_i64(n: i64) -> Option<Self> {
                Some(n.into())
            }

            fn from_u64(n: u64) -> Option<Self> {
                Some(n.into())
            }

            fn from_i128(n: i128) -> Option<Self> {
                Some(n.into())
            }

            fn from_u128(n: u128) -> Option<Self> {
                Some(n.into())
            }

            fn from_f32(x: f32) -> Option<Self> {
                Some(x.into())
            }

            fn from_f64(x: f64) -> Option<Self> {
                Some(x.into())
            }
        }
    };
}
#[cfg(feature = "apd")]
exact_inputs!(Decimal);
#[cfg(feature = "apb")]
exact_inputs!(Float);
