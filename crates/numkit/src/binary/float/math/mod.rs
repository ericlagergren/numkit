//! Binary elementary functions. Share the integer fixed-point kernels with
//! decimal math, keeping the floating exponent separate from the workspace.

use num_integer::Integer;
use num_traits::{Signed, ToPrimitive};

use super::{Context, Float};
use crate::{
    BigInt, BigUint, MAX_EXPONENT, Rounding, Status,
    math::{MATH_PLACES, Work},
};

mod atan_pi;
mod exp;
mod logaddexp;
mod roots;
mod shifted;
mod special;
mod trig;

impl Work {
    /// Magnitude of x in fixed-point units, after removing a power of two.
    /// The caller bounds the integer part before making this shift.
    fn scaled(&self, x: &Float, remove: i64) -> BigInt {
        let shift = x.exp - remove + self.bits() as i64;
        let n = if shift >= 0 {
            &x.sig << shift
        } else if -shift >= x.precision() as i64 {
            BigUint::ZERO
        } else {
            &x.sig >> -shift
        };
        n.into()
    }

    /// Signed input in fixed-point units.
    fn input(&self, x: &Float) -> BigInt {
        let v = self.scaled(x, 0);
        if x.neg { -v } else { v }
    }

    /// Restore a floating exponent without rounding to the target precision.
    fn value(&self, n: BigInt, shift: i64) -> Float {
        Float::finite(
            n.is_negative(),
            n.into_parts().1,
            shift - self.bits() as i64,
        )
    }

    /// Natural log of a nonzero magnitude, with a mantissa in [1, 2).
    fn log_abs(&self, x: &Float) -> BigInt {
        let k = x.adjusted();
        self.ln_mantissa(&self.scaled(x, k)) + self.ln2() * k
    }

    /// Compute exp(x) as 2^k exp(r) with 0 <= r < ln(2).
    fn exponential(&self, x: &BigInt) -> Float {
        let (k, r) = x.div_mod_floor(&self.ln2());
        let exp = k
            .to_i64()
            .unwrap_or(if k.is_negative() { i64::MIN } else { i64::MAX });
        self.value(
            self.one() + self.exp_m1(&r),
            exp.clamp(-2 * MAX_EXPONENT, 2 * MAX_EXPONENT),
        )
    }
}

impl Context {
    /// Allow for cancellation and reduction as well as the kernel guard
    /// bits. Three bits per decimal place is a conservative lower bound.
    fn work(&mut self, extra: i64) -> Option<Work> {
        let bits = self.precision() as u64 + extra.max(0) as u64;
        let places = bits.div_ceil(3) + 32;
        if self.exact || places > MATH_PLACES as u64 {
            self.flags |= Status::INSUFFICIENT_STORAGE;
            return None;
        }
        Some(Work::new(places as usize))
    }

    /// Final rounding of a known inexact approximation.
    fn approximate(&mut self, x: &Float) -> Float {
        self.flags |= Status::INEXACT | Status::ROUNDED;
        if x.adjusted() < self.exponents().0 {
            self.flags |= Status::UNDERFLOW | Status::SUBNORMAL;
        }
        self.round(x)
    }

    /// Apply a correction too small to reach the last input bit or a
    /// rounding boundary, except when the leading term lies on one.
    fn near(&mut self, x: &Float, negative: bool) -> Float {
        if self.exact {
            return self.invalid();
        }
        let e = x.exp.min(x.adjusted() - self.precision() as i64) - 4;
        self.add(x, &Float::finite(negative, BigUint::ONE, e))
    }

    /// A finite nonzero result beyond even the widest exponent range.
    fn extreme(&mut self, neg: bool, large: bool) -> Float {
        let e = if large {
            2 * MAX_EXPONENT
        } else {
            -2 * MAX_EXPONENT
        };
        self.finish(neg, BigUint::ONE, e, false)
    }

    /// Evaluate a fixed-point function and round only its final result.
    fn evaluate(&mut self, extra: i64, f: impl FnOnce(&Work) -> BigInt) -> Float {
        let Some(w) = self.work(extra) else {
            return Float::NAN;
        };
        self.approximate(&w.value(f(&w), 0))
    }

    /// Circle constant.
    pub fn pi(&mut self) -> Float {
        self.evaluate(0, Work::pi)
    }

    /// Euler's number.
    pub fn e(&mut self) -> Float {
        self.exp(&Float::ONE)
    }

    /// Explicitly override the rounding direction for a square root.
    pub fn sqrt_round(&mut self, x: &Float, mode: Rounding) -> Float {
        let mut c = self.with_rounding(mode);
        let z = c.sqrt(x);
        self.flags = c.flags;
        z
    }
}

impl Float {
    /// Extra fractional bits needed to distinguish the magnitude from one.
    fn near_one(&self) -> i64 {
        if (-1..=0).contains(&self.adjusted()) && self.sig != BigUint::ONE {
            -(self.abs() - Self::ONE).adjusted()
        } else {
            0
        }
    }

    /// A nonzero integral part and a signed displacement so small that
    /// rounding an elementary function can depend on its direction.
    fn near_integer(&self, bits: usize) -> Option<(i64, Self)> {
        if self.exp >= -(bits as i64 + 8) || !(-1..=60).contains(&self.adjusted()) {
            return None;
        }
        let (whole, mut delta) = self.split().ok()?;
        let mut n = whole.integer()?;
        if delta.adjusted() == -1 {
            let step = if self.neg { -1 } else { 1 };
            n += step;
            delta -= Self::from(step);
        }
        (delta.adjusted() < -(bits as i64 + 8)).then_some((n, delta))
    }

    /// The first nonlinear correction lies below the last significant bit.
    fn tiny(&self, cx: &Context) -> bool {
        self.adjusted() < -(cx.precision() as i64 + 8) && 2 * (self.adjusted() + 1) < self.exp
    }
}

/// Convenience methods follow the default binary context, like division.
macro_rules! functions {
    ($($name:ident $(($($arg:ident: $ty:ty),+))? $(-> $result:ty)?;)*) => {$(
        #[doc = concat!("Evaluate [`Context::",stringify!($name),"`] with [`Context::DEFAULT`].")]
        pub fn $name(&self, $($($arg: $ty),+)?) -> functions!(@out $($result)?) {
            Context::default().$name(self, $($($arg),+)?)
        }
    )*};
    (@out) => {Self};
    (@out $ty:ty) => {$ty};
}

impl Float {
    /// Circle constant at the default binary precision.
    pub fn pi() -> Self {
        Context::default().pi()
    }
    /// Euler's number at the default binary precision.
    pub fn e() -> Self {
        Context::default().e()
    }

    functions! {
        sqrt; cbrt; hypot(y: &Self); hypot3(y: &Self, z: &Self);
        nth_root(n: u32); recip_nth_root(n: u32);
        pow_ratio(numerator: i32, denominator: u32);
        exp; exp_m1; exp2; ln; ln_1p; log2; log10; log2p1; log10p1; log_base(base: &Self);
        exp2m1; exp10; exp10m1; logaddexp(y: &Self);
        pow(y: &Self); powi(n: i32);
        sin; cos; tan; sin_cos -> (Self, Self); sin_pi; cos_pi; tan_pi; sinc_pi;
        asin; acos; atan; atan2(x: &Self);
        asin_pi; acos_pi; atan_pi; atan2_pi(x: &Self);
        sinh; cosh; tanh; asinh; acosh; atanh;
        erf; erfc; gamma;
    }
}
