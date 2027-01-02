//! Directed binary elementary functions and final rounding.
use super::{Context, Float};
use crate::{BigUint, MAX_EXPONENT, Rounding, Status, real::BinaryReal};

mod atan_pi;
mod exp;
mod logaddexp;
mod roots;
mod shifted;
mod special;
mod trig;

/// Shared dyadic endpoints for the circle constant. Leave room for
/// the Chudnovsky products and the scaled integer square root.
fn turn_pi_bounds(bits: usize) -> Option<(Float, Float)> {
    if !Context::fits_bits(8 * bits + 1024) {
        return None;
    }
    let (lo, hi) = crate::math::pi_bounds(bits);
    let e = -(bits as i64);
    Some((Float::finite(false, lo, e), Float::finite(false, hi, e)))
}

impl Context {
    /// Double the working bits through the largest supported context.
    /// Always try the capacity itself before reporting exhaustion.
    fn refinement_bits(self) -> impl Iterator<Item = usize> {
        let first = (self.precision() + 32).min(Self::MAX_PRECISION);
        core::iter::successors(Some(first), |&bits| {
            (bits < Self::MAX_PRECISION).then(|| (bits * 2).min(Self::MAX_PRECISION))
        })
    }

    /// Apply a correction too small to reach the last input bit or any
    /// adjacent rounding boundary, except when `x` itself lies on one.
    ///
    /// Let `a = x.adjusted()` and `g = max(a - p - 1, etiny - 1)`. Every
    /// rounding boundary (grid point or midpoint, including the half-ULP
    /// step `2^(a - p - 1)` below `2^a`) is a multiple of `2^g`.
    /// - If `x.exp >= g`, `x` lies on a boundary, so every other boundary
    ///   is at distance at least `2^g`, and `e <= a - p - 4 < g`.
    /// - If `x.exp < g`, `x` is off-grid at distance at least `2^x.exp`
    ///   from any boundary, and `e <= x.exp - 4 < x.exp`.
    ///
    /// Callers must ensure `0 < |v - x| < 2^min(x.exp, g)` with sign `negative`.
    fn near(&mut self, x: &Float, negative: bool) -> Float {
        if self.exact {
            return self.storage();
        }
        debug_assert!(x.is_finite() && !x.is_zero());
        let e = x.exp.min(x.adjusted() - self.precision() as i64) - 4;
        self.add(x, &Float::finite(negative, BigUint::ONE, e))
    }

    /// Binary logarithm magnitude at the first overflowing power of two
    /// or at the midpoint between zero and the smallest subnormal.
    const fn log2_range_limit(&self, large: bool) -> i64 {
        if large {
            self.exponents().1 + 1
        } else {
            1 - self.etiny()
        }
    }

    /// A finite result at or above the first overflowing power of two,
    /// or with magnitude strictly between zero and half the least subnormal.
    fn extreme(&mut self, neg: bool, large: bool) -> Float {
        let limit = self.log2_range_limit(large);
        let e = if large { limit } else { -limit - 1 };
        self.finish(neg, BigUint::ONE, e, false)
    }

    /// A result must agree including direction, sign and exception flags.
    /// For an inexact result exclude the rounded number itself as well.
    fn agreed(&mut self, lo: &Float, hi: &Float) -> Option<Float> {
        let mut left = *self;
        left.clear_status();
        let mut right = left;
        let a = left.round(lo);
        let b = right.round(hi);
        if a != b
            || a.neg != b.neg
            || left.flags != right.flags
            || (lo != hi && lo <= &a && &a <= hi)
        {
            return None;
        }
        self.flags |= left.flags;
        Some(a)
    }

    /// Reuse the directed binary point kernels, which use only basic
    /// arithmetic, square roots and rigorously bounded series.
    fn certified(&mut self, expr: BinaryReal) -> Float {
        self.certified_bounds(expr, Self::agreed)
    }

    /// Refine an expression until its bounds determine the final rounding.
    fn certified_bounds(
        &mut self,
        expr: BinaryReal,
        round: impl Fn(&mut Self, &Float, &Float) -> Option<Float>,
    ) -> Float {
        if self.exact {
            return self.storage();
        }
        let mut eval = expr.evaluator();
        let mut bits = self.precision() + 16;
        while let Ok(work) = Self::new(bits) {
            if eval.refine_with(&work).is_err() {
                break;
            }
            if let Some(bounds) = eval.bounds() {
                let (lo, hi) = bounds.as_bounds();
                if let Some(y) = round(self, lo, hi) {
                    return y;
                }
            }
            bits *= 2;
        }
        self.storage()
    }

    /// Apply a point kernel to a finite operand without rounding it.
    fn unary(&mut self, x: &Float, f: impl FnOnce(BinaryReal) -> BinaryReal) -> Float {
        match BinaryReal::from_exact(x.clone()) {
            Ok(point) => self.certified(f(point)),
            Err(_) => self.invalid(),
        }
    }

    /// Circle constant.
    pub fn pi(&mut self) -> Float {
        self.certified(BinaryReal::pi())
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
    /// A nonzero integral part and a signed displacement so small that
    /// rounding an elementary function can depend on its direction.
    ///
    /// Requiring `adjusted in -1..=60` keeps `n != 0` within `i64` (up to
    /// `2^61`), and `delta.adjusted() < -(bits + 8)` gives `|delta| < 2^-(bits + 8)`.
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

    /// True when any nonlinear correction `|Delta| <= x^2` lies strictly
    /// below both the input's LSB and every adjacent rounding boundary.
    ///
    /// With `a = self.adjusted()`:
    /// - `a < -(p + 8)` implies `2(a + 1) < a - p - 6 < a - p - 1`, so
    ///   `x^2 < 2^(2a + 2) < 2^(a - p - 1)` (half-ULP even below `2^a`).
    /// - `2(a + 1) < self.exp` implies `x^2 < 2^(2a + 2) <= 2^(self.exp - 1)`,
    ///   covering subnormals, below-`etiny` inputs, and significands longer than `p`.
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
