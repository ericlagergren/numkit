//! Enclose 2^x−1, 10^x and 10^x−1 with one final rounding.

use super::{BigUint, Context, Float, Rounding, base_log, correction};
use crate::MAX_EXPONENT;

/// The exact coefficient of 10^n has at most 3n bits. Probe storage
/// before exponentiating a compact input in a wide destination.
fn decimal_power(n: i64) -> Option<Float> {
    let bits = usize::try_from(3 * n).ok()?;
    Context::fits_bits(bits)
        .then(|| Float::finite(false, num_traits::Pow::pow(BigUint::from(5u8), n as u64), n))
}

/// Bound (exp(v)−1)/v = 1 + v/2! + v²/3! + ... for 0 ≤ v ≤ 1/4.
/// The omitted tail is less than twice its first term.
fn factor(a: &Float, b: &Float, down: &mut Context, up: &mut Context) -> Option<(Float, Float)> {
    let mut lo = Float::ONE;
    let mut hi = Float::ONE;
    let (mut l, mut h) = (Float::ONE, Float::ONE);
    let bits = down.precision();
    for j in 1..=bits {
        let n = Float::from(j + 1);
        l = down.mul(&l, a);
        l = down.div(&l, &n);
        h = up.mul(&h, b);
        h = up.div(&h, &n);
        if h.is_zero() || h.adjusted() < -(bits as i64) {
            h.exp += 1;
            return Some((lo, up.add(&hi, &h)));
        }
        lo = down.add(&lo, &l);
        hi = up.add(&hi, &h);
    }
    None
}

/// Square positive endpoints with the exponent separate. The input
/// bound and reduction give at most 64 steps. Guard each doubling
/// before using a scaled result outside the working exponent range.
fn square(mut x: Float, count: i64, c: &mut Context) -> Option<Float> {
    for _ in 0..count {
        let k = x.adjusted();
        if k.unsigned_abs() > (2 * MAX_EXPONENT) as u64 {
            return None;
        }
        x.exp -= k;
        x = c.mul(&x, &x);
        x.exp += 2 * k;
    }
    Some(x)
}

/// With no squarings, enclose the shifted answer at the scale of x.
/// Otherwise enclose the power and defer subtraction to projection.
fn bounds(x: &Float, decimal: bool, count: i64, bits: usize) -> Option<(Float, Float, i64)> {
    let c = Context::new(bits).ok()?;
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let (l2, h2) = correction(&Float::ONE, &Float::ONE, &mut down, &mut up)?;
    let (l, h) = base_log(l2, h2, decimal, &mut down, &mut up)?;
    let k = x.adjusted();
    let m = Float::finite(false, x.sig.clone(), x.exp - k);
    let lo = down.mul(&m, &l);
    let hi = up.mul(&m, &h);
    let mut a = lo.clone();
    let mut b = hi.clone();
    a.exp += k - count;
    b.exp += k - count;
    let (l, h) = factor(&a, &b, &mut down, &mut up)?;
    if count == 0 && !x.neg {
        return Some((down.mul(&lo, &l), up.mul(&hi, &h), k));
    }
    let lower = down.fma(&a, &l, &Float::ONE);
    let upper = up.fma(&b, &h, &Float::ONE);
    if count == 0 {
        // exp(−v)−1 = −v × factor(v) / exp(v).
        let p = down.mul(&lo, &l);
        let q = up.mul(&hi, &h);
        return Some((-up.div(&q, &lower), -down.div(&p, &upper), k));
    }
    let (left, right) = if x.neg {
        (down.div(&Float::ONE, &upper), up.div(&Float::ONE, &lower))
    } else {
        (lower, upper)
    };
    Some((
        square(left, count, &mut down)?,
        square(right, count, &mut up)?,
        0,
    ))
}

impl Context {
    /// Round 2^x−1 once, preserving signed zero. Negative infinity gives
    /// −1. Integer powers need no series. An unresolved series raises
    /// [`crate::Status::INSUFFICIENT_STORAGE`] and returns NaN.
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::UNLIMITED;
    /// assert_eq!(c.exp2m1(&Float::from(8)), Float::from(255));
    /// ```
    pub fn exp2m1(&mut self, x: &Float) -> Float {
        self.shifted_exp(x, false)
    }

    /// Round 10^x in the context. Either signed zero gives one.
    /// Negative infinity gives positive zero. Negative integer powers
    /// repeat in binary and signal [`crate::Status::INVALID_OPERATION`]
    /// in an exact context. An unresolved series gives a quiet NaN
    /// with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::UNLIMITED;
    /// assert_eq!(c.exp10(&Float::from(3)), Float::from(1000));
    /// ```
    pub fn exp10(&mut self, x: &Float) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_zero() {
            return Float::ONE;
        }
        if x.is_infinite() {
            return if x.neg { Float::ZERO } else { Float::INFINITY };
        }
        if self.exact && x.neg && x.is_integer() {
            return self.invalid();
        }
        // Beyond these limits the power lies outside even the widest
        // exponent range, including half the least subnormal.
        if x.abs() >= Float::from(MAX_EXPONENT) {
            return self.extreme(false, !x.neg);
        }
        if let Some(n) = x.integer()
            && n > 0
        {
            if 3 * n >= self.log2_range_limit(true) {
                return self.extreme(false, true);
            }
            // 5^n is odd and has more than 2n bits. Larger n cannot
            // give an exact result or a midpoint at precision p.
            if n <= self.precision() as i64 / 2 {
                return match decimal_power(n) {
                    Some(power) => self.round(&power),
                    None => self.storage(),
                };
            }
        }
        if self.exact {
            return self.storage();
        }
        if x.adjusted() < -(self.precision() as i64 + 5) {
            // |10^x − 1| < 2 ln(10) |x| < 2^(−p−2).
            return self.near(&Float::ONE, x.neg);
        }
        // At least one squaring selects the unshifted power enclosure.
        let count = (x.adjusted() + 5).max(1);
        self.refine_shifted(|bits| bounds(x, true, count, bits), Self::round)
    }

    /// Round 10^x−1 once. Special values follow [`Self::exp2m1`].
    /// Negative integer powers repeat in binary and are invalid
    /// in an exact context.
    pub fn exp10m1(&mut self, x: &Float) -> Float {
        self.shifted_exp(x, true)
    }

    /// Resolve exact results and range limits before reduction.
    fn shifted_exp(&mut self, x: &Float, decimal: bool) -> Float {
        if x.is_nan() || x.is_zero() {
            return self.round(x);
        }
        if x.is_infinite() {
            return if x.neg { -Float::ONE } else { Float::INFINITY };
        }
        if self.exact && decimal && x.neg && x.is_integer() {
            return self.invalid();
        }
        // For x < −(p+5), 0 < base^x < 2^(−p−5). Even below a
        // power of two, half the p-bit spacing at 1 is 2^(−p−1).
        if x.neg && *x < -Float::from(self.precision() + 5) {
            return if self.exact {
                self.storage()
            } else {
                self.near(&-Float::ONE, false)
            };
        }
        // At the first overflowing power of two, subtracting one can
        // keep the binary result in range. One extra exponent suffices
        // to put it beyond the widest context's range under every mode.
        let limit = MAX_EXPONENT + if decimal { 1 } else { 2 };
        if *x >= Float::from(limit) {
            return self.extreme(false, true);
        }
        if let Some(n) = x.integer() {
            if !decimal {
                if n > self.log2_range_limit(true) {
                    return self.extreme(false, true);
                }
                // The binary adder retains a guard and sticky bit even
                // when the exponent gap exceeds the destination width.
                return self.sub(&Float::finite(false, BigUint::ONE, n), &Float::ONE);
            }
            // 10^n−1 is odd and has more than 3n bits. Beyond p+1
            // bits neither an exact result nor a midpoint is possible.
            if n > 0 {
                if 3 * n >= self.log2_range_limit(true) {
                    return self.extreme(false, true);
                }
                if n <= (self.precision() as i64 + 1) / 3 {
                    return match decimal_power(n) {
                        Some(power) => self.sub(&power, &Float::ONE),
                        None => self.storage(),
                    };
                }
            }
        }
        if self.exact {
            return self.storage();
        }
        // The guards leave |x| < 2^60, hence at most 64 squarings.
        // v = |x| ln(base) / 2^count < 2 ln(10) / 32 < 1/4.
        let count = (x.adjusted() + 5).max(0);
        let project: fn(&mut Self, &Float) -> Float = if count == 0 {
            Self::round
        } else {
            |c, v| c.sub(v, &Float::ONE)
        };
        self.refine_shifted(|bits| bounds(x, decimal, count, bits), project)
    }
}
