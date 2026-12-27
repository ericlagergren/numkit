//! Traits of reduced fractions. Results are exact. Operators and the methods
//! here panic if a bounded component overflows, as primitive integers do
//! with overflow checks, so generic code that must not panic needs the
//! checked traits.

use ::num_traits::{
    Bounded, CheckedAdd, CheckedDiv, CheckedMul, CheckedNeg, CheckedRem, CheckedSub, ConstOne,
    ConstZero, FromPrimitive, Inv, Num, One, Pow, Signed, ToPrimitive, Zero,
};

use super::arithmetic::powers;
#[cfg(feature = "alloc")]
use crate::Rational;
use crate::{
    ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256, operators::check,
};

/// Implementations with the same source for every width. The checked methods
/// of the bounded types take their operands by value.
macro_rules! ratio {
    ($t:ident [$($deref:tt)?]) => {
        impl Zero for $t {
            fn zero() -> Self {
                Self::ZERO
            }

            fn is_zero(&self) -> bool {
                self == &Self::ZERO
            }
        }

        impl One for $t {
            fn one() -> Self {
                Self::ONE
            }

            fn is_one(&self) -> bool {
                self == &Self::ONE
            }
        }

        impl ConstZero for $t {
            const ZERO: Self = Self::ZERO;
        }

        impl ConstOne for $t {
            const ONE: Self = Self::ONE;
        }

        impl Num for $t {
            type FromStrRadixErr = ConversionError;

            /// Only decimal components are supported.
            fn from_str_radix(s: &str, radix: u32) -> Result<Self, ConversionError> {
                if radix == 10 {
                    s.parse()
                } else {
                    Err(ConversionError::Invalid)
                }
            }
        }

        /// Zero has no sign, as for integers.
        impl Signed for $t {
            #[track_caller]
            fn abs(&self) -> Self {
                if self.is_negative() {
                    -self
                } else {
                    self.clone()
                }
            }

            #[track_caller]
            fn abs_sub(&self, other: &Self) -> Self {
                if self <= other {
                    Self::ZERO
                } else {
                    self - other
                }
            }

            fn signum(&self) -> Self {
                if self.is_negative() {
                    -Self::ONE
                } else if self.is_positive() {
                    Self::ONE
                } else {
                    Self::ZERO
                }
            }

            fn is_positive(&self) -> bool {
                self > &Self::ZERO
            }

            fn is_negative(&self) -> bool {
                self < &Self::ZERO
            }
        }

        ratio! {
            @checked $t [$($deref)?];
            CheckedAdd checked_add +;
            CheckedSub checked_sub -;
            CheckedMul checked_mul *;
        }

        impl CheckedDiv for $t {
            fn checked_div(&self, v: &Self) -> Option<Self> {
                Self::checked_div($($deref)? self, $($deref)? v).ok()
            }
        }

        impl CheckedRem for $t {
            fn checked_rem(&self, v: &Self) -> Option<Self> {
                Self::checked_rem($($deref)? self, $($deref)? v).ok()
            }
        }

        powers!($t, |x, k| check(x.checked_powi(k)), |x| check(x.checked_recip()));
    };
    (@checked $t:ident [*]; $($trait:ident $method:ident $op:tt;)+) => {
        $(
            impl $trait for $t {
                fn $method(&self, v: &Self) -> Option<Self> {
                    Self::$method(*self, *v).ok()
                }
            }
        )+

        impl CheckedNeg for $t {
            fn checked_neg(&self) -> Option<Self> {
                Self::ZERO.checked_sub(*self).ok()
            }
        }
    };
    // Unbounded sums and products always fit.
    (@checked $t:ident []; $($trait:ident $method:ident $op:tt;)+) => {
        $(
            impl $trait for $t {
                fn $method(&self, v: &Self) -> Option<Self> {
                    Some(self $op v)
                }
            }
        )+

        impl CheckedNeg for $t {
            fn checked_neg(&self) -> Option<Self> {
                Some(-self)
            }
        }
    };
}

/// Every integer is a reduced fraction over one. Hence the signed endpoints
/// of the numerator are also the extreme values.
macro_rules! bounded {
    ($($t:ident $n:ty;)+) => {$(
        ratio!($t [*]);

        impl Bounded for $t {
            fn min_value() -> Self {
                Self::from_integer(<$n>::MIN)
            }

            fn max_value() -> Self {
                Self::from_integer(<$n>::MAX)
            }
        }

        /// Integer output truncates toward zero. Binary output rounds to
        /// nearest, ties to even.
        impl ToPrimitive for $t {
            fn to_i64(&self) -> Option<i64> {
                ToPrimitive::to_i64(&self.trunc().numerator())
            }

            fn to_u64(&self) -> Option<u64> {
                ToPrimitive::to_u64(&self.trunc().numerator())
            }

            fn to_i128(&self) -> Option<i128> {
                ToPrimitive::to_i128(&self.trunc().numerator())
            }

            fn to_u128(&self) -> Option<u128> {
                ToPrimitive::to_u128(&self.trunc().numerator())
            }

            fn to_f32(&self) -> Option<f32> {
                Some(Self::to_f32(self).value())
            }

            fn to_f64(&self) -> Option<f64> {
                Some(Self::to_f64(self).value())
            }
        }

        /// Every conversion is exact, including those from binary fractions.
        impl FromPrimitive for $t {
            fn from_i64(n: i64) -> Option<Self> {
                n.try_into().ok().map(Self::from_integer)
            }

            fn from_u64(n: u64) -> Option<Self> {
                n.try_into().ok().map(Self::from_integer)
            }

            fn from_i128(n: i128) -> Option<Self> {
                n.try_into().ok().map(Self::from_integer)
            }

            fn from_u128(n: u128) -> Option<Self> {
                n.try_into().ok().map(Self::from_integer)
            }

            fn from_f32(x: f32) -> Option<Self> {
                Self::from_f32(x).ok()
            }

            fn from_f64(x: f64) -> Option<Self> {
                Self::from_f64(x).ok()
            }
        }
    )+};
}
bounded! {
    Rational32 i32;
    Rational64 i64;
    Rational128 i128;
    Rational256 Fixed256<0>;
}

#[cfg(feature = "alloc")]
ratio!(Rational []);

/// The integer part of a promoted fraction can still be small.
#[cfg(feature = "alloc")]
impl ToPrimitive for Rational {
    fn to_i64(&self) -> Option<i64> {
        self.to_i128()?.try_into().ok()
    }

    fn to_u64(&self) -> Option<u64> {
        self.to_u128()?.try_into().ok()
    }

    fn to_i128(&self) -> Option<i128> {
        Rational256::try_from(self.trunc()).ok()?.to_i128()
    }

    fn to_u128(&self) -> Option<u128> {
        Rational256::try_from(self.trunc()).ok()?.to_u128()
    }

    fn to_f32(&self) -> Option<f32> {
        Some(Self::to_f32(self).value())
    }

    fn to_f64(&self) -> Option<f64> {
        Some(Self::to_f64(self).value())
    }
}

/// Every finite input is exact.
#[cfg(feature = "alloc")]
impl FromPrimitive for Rational {
    fn from_i64(n: i64) -> Option<Self> {
        Some(Self::from_integer(n.into()))
    }

    fn from_u64(n: u64) -> Option<Self> {
        Some(Self::from_integer(n.into()))
    }

    fn from_i128(n: i128) -> Option<Self> {
        Some(Self::from_integer(n))
    }

    fn from_u128(n: u128) -> Option<Self> {
        Rational256::from_u128(n).map(Self::from)
    }

    fn from_f32(x: f32) -> Option<Self> {
        Self::from_f32(x).ok()
    }

    fn from_f64(x: f64) -> Option<Self> {
        Self::from_f64(x).ok()
    }
}

/// Exact multiplication and addition of any mix of owned and borrowed operands.
#[cfg(feature = "alloc")]
mod fused {
    use num_traits::MulAdd;

    use crate::Rational;

    /// Accept the same owned and borrowed combinations as multiplication
    /// followed by addition. The shared kernel borrows all three operands.
    macro_rules! fused {
        ($a:ty, $b:ty, $c:ty) => {
            impl MulAdd<$b, $c> for $a {
                type Output = Rational;

                fn mul_add(self, b: $b, c: $c) -> Rational {
                    Rational::mul_add(&self, &b, &c)
                }
            }
        };
    }

    fused!(Rational, Rational, Rational);
    fused!(Rational, Rational, &Rational);
    fused!(Rational, &Rational, Rational);
    fused!(Rational, &Rational, &Rational);
    fused!(&Rational, Rational, Rational);
    fused!(&Rational, Rational, &Rational);
    fused!(&Rational, &Rational, Rational);
    fused!(&Rational, &Rational, &Rational);
}
