//! Checked arithmetic, powers, reciprocals and Euclidean division of decimals.

use ::num_traits::{
    CheckedAdd, CheckedDiv, CheckedEuclid, CheckedMul, CheckedNeg, CheckedRem, CheckedSub, Euclid,
    Inv, Pow,
};

#[cfg(feature = "alloc")]
use crate::Decimal;
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DecimalArithmetic, DecimalDivRem,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, NumericPrecision, Scaled96, Scaled128, Scaled256, operators::check,
};

/// A missing result means a nonfinite operand, a zero divisor or an output
/// that does not fit exactly. On floats and runtime scales the quotient must
/// fit at scale zero. Quotient and remainder narrow independently, so one
/// can exist without the other.
macro_rules! checked_euclid {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        impl$(<$(const $s: i16),+>)? CheckedEuclid for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn checked_div_euclid(&self, v: &Self) -> Option<Self> {
                self.try_div_euclid(v).ok()
            }

            fn checked_rem_euclid(&self, v: &Self) -> Option<Self> {
                self.try_rem_euclid(v).ok()
            }

            fn checked_div_rem_euclid(&self, v: &Self) -> Option<(Self, Self)> {
                self.try_div_rem_euclid(v).ok()
            }
        }
    };
}

/// Checked arithmetic returns `None` where the operator panics. Products and
/// quotients round to nearest, ties to even, as the operators do.
macro_rules! fixed {
    (@checked $trait:ident $method:ident $try:ident [$($g:tt)*] $t:ty, [$($w:tt)*]) => {
        impl<$($g)*> $trait for $t $($w)* {
            fn $method(&self, v: &Self) -> Option<Self> {
                self.$try(v).ok()
            }
        }
    };
    (@binary $($t:tt)+) => {
        fixed!(@checked CheckedAdd checked_add try_add $($t)+);
        fixed!(@checked CheckedSub checked_sub try_sub $($t)+);
        fixed!(@checked CheckedMul checked_mul try_mul $($t)+);
        fixed!(@checked CheckedDiv checked_div try_div $($t)+);
        fixed!(@checked CheckedRem checked_rem try_rem $($t)+);
    };
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?) => {
        fixed!(@binary [$($(const $s: i16),+)?] $t$(<$($s),+>)?, [$(where (): NumericPrecision<$prec>)?]);

        impl$(<$(const $s: i16),+>)? CheckedNeg for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            fn checked_neg(&self) -> Option<Self> {
                self.try_neg().ok()
            }
        }

        /// Panics on a zero divisor and on a quotient outside the type. A
        /// negative scale stores only multiples of its quantum.
        impl$(<$(const $s: i16),+>)? Euclid for $t$(<$($s),+>)? $(where (): NumericPrecision<$prec>)? {
            #[track_caller]
            fn div_euclid(&self, v: &Self) -> Self {
                check(self.try_div_euclid(v))
            }

            #[track_caller]
            fn rem_euclid(&self, v: &Self) -> Self {
                check(self.try_rem_euclid(v))
            }

            #[track_caller]
            fn div_rem_euclid(&self, v: &Self) -> (Self, Self) {
                check(self.try_div_rem_euclid(v))
            }
        }

        checked_euclid!($t$(<$($s),+>)? $(where $prec)?);
    };
}

fixed!(Fixed32<S>);
fixed!(Fixed64<S>);
fixed!(Fixed96<S>);
fixed!(Fixed128<S>);
fixed!(Fixed256<S>);
fixed!(Numeric<P, S> where P);
fixed!(Compact64);
fixed!(Scaled96);
fixed!(Scaled128);
fixed!(Scaled256);
fixed!(DotNetDecimal);

/// Integer powers and reciprocals of owned and borrowed values, with the same
/// ownership forms that `num-traits` provides for `f64`.
macro_rules! powers {
    ($t:ident, |$x:ident, $k:ident| $pow:expr, |$y:ident| $inv:expr) => {
        impl Pow<i32> for &$t {
            type Output = $t;

            #[track_caller]
            fn pow(self, $k: i32) -> $t {
                let $x = self;
                $pow
            }
        }

        impl Pow<&i32> for &$t {
            type Output = $t;

            #[track_caller]
            fn pow(self, k: &i32) -> $t {
                Pow::pow(self, *k)
            }
        }

        impl Pow<i32> for $t {
            type Output = Self;

            #[track_caller]
            fn pow(self, k: i32) -> Self {
                Pow::pow(&self, k)
            }
        }

        impl Pow<&i32> for $t {
            type Output = Self;

            #[track_caller]
            fn pow(self, k: &i32) -> Self {
                Pow::pow(&self, *k)
            }
        }

        impl Inv for &$t {
            type Output = $t;

            #[track_caller]
            fn inv(self) -> $t {
                let $y = self;
                $inv
            }
        }

        impl Inv for $t {
            type Output = Self;

            #[track_caller]
            fn inv(self) -> Self {
                Inv::inv(&self)
            }
        }
    };
}
pub(super) use powers;

/// Powers match `try_powi`, so zero to the zeroth power is NaN. An undecided
/// rounding also gives NaN, as in `pow_round`.
///
/// Euclidean division is exact wherever the checked form succeeds. Special
/// operands follow the `f64` methods.
macro_rules! floating {
    // Decimal's + requests an exact sum. After the exact Euclidean
    // remainder failed to fit, round the adjustment at working precision.
    (@adjust Decimal, $r:ident, $v:ident) => {{
        let mut cx = crate::Context::DEFAULT;
        cx.add(&$r, &$v.abs())
    }};
    (@adjust $t:ident, $r:ident, $v:ident) => { $r + $v.abs() };
    ($($t:ident)+) => {$(
        powers!($t, |x, k| x.try_powi(k).unwrap_or($t::NAN), |x| $t::ONE / x);

        impl Euclid for $t {
            /// A quotient beyond the precision rounds as in `self / v`.
            fn div_euclid(&self, v: &Self) -> Self {
                match self.try_div_euclid(v) {
                    Ok(q) => q,
                    // A negative number needs a whole step of either sign.
                    Err(_) if v.is_infinite() && self.is_finite() && *self < Self::ZERO => {
                        Self::ONE.with_sign(!v.is_sign_negative())
                    }
                    Err(_) => self / v,
                }
            }

            /// Rounding a tiny negative dividend can give the divisor.
            fn rem_euclid(&self, v: &Self) -> Self {
                self.try_rem_euclid(v).unwrap_or_else(|_| {
                    let r = self % v;
                    if r < Self::ZERO { floating!(@adjust $t, r, v) } else { r }
                })
            }
        }

        checked_euclid!($t);
    )+};
}
floating!(Bid32 Bid64 Bid96 Bid128 Bid256 Dpd32 Dpd64 Dpd96 Dpd128 Dpd256);

#[cfg(feature = "alloc")]
floating!(Decimal);
