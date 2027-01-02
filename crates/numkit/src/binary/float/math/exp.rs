//! Exponentials, logarithms and powers.

use num_traits::ToPrimitive;

use super::{BigUint, BinaryReal, Context, Float, MAX_EXPONENT, Status};

/// An upper bound on ln(2) in units of 2^-128. Sum the first 40 terms
/// of 2 atanh(1/3), then bound the tail by 9/8 times its first term.
const LN_2_UPPER: u128 = 0xb172_17f7_d1cf_79ab_c9e3_b398_03f2_f6b0;

impl Float {
    /// Whether this value is a finite integer.
    pub const fn is_integer(&self) -> bool {
        self.is_finite() && self.exp >= 0
    }

    /// Find an exact 2^k-th root of a positive value other than one.
    /// Each step halves both the exponent and the significand bit length.
    fn dyadic_root(&self, k: i64) -> Option<Self> {
        if k > i64::from(self.exp.trailing_zeros()) || k >= 63 {
            return None;
        }
        let mut n = self.sig.clone();
        if n != BigUint::ONE {
            if n.bits() <= 1 << k {
                return None;
            }
            for _ in 0..k {
                let r = n.sqrt();
                if &r * &r != n {
                    return None;
                }
                n = r;
            }
        }
        Some(Self::finite(false, n, self.exp >> k))
    }

    /// Extract an integer exponent without allocating for a large shift.
    pub(super) fn integer(&self) -> Option<i64> {
        if !self.is_integer() || self.adjusted() >= 63 {
            return None;
        }
        let n = self.sig.to_i64()? << self.exp;
        Some(if self.neg { -n } else { n })
    }
}

impl Context {
    /// Compare |x| against an upper bound on n ln(2) for the power of two
    /// at either range limit. Account for scaling and subtracting one
    /// before rounding an overflowing exponential.
    pub(super) fn exp_outside_range(
        &self,
        x: &Float,
        large: bool,
        scale: i64,
        minus_one: bool,
    ) -> bool {
        let limit = self.log2_range_limit(large) + scale;
        let mut bound = BigUint::from(LN_2_UPPER) * limit as u64;
        if minus_one {
            // ln(2^n + 1) = n ln(2) + ln(1 + 2^-n) < n ln(2) + 2^-n.
            let shift = 128 - limit.min(128);
            bound += BigUint::ONE << shift;
        }
        let threshold = Float::finite(false, bound, -128);
        !x.cmp_abs(&threshold).is_lt()
    }

    /// Natural exponential.
    pub fn exp(&mut self, x: &Float) -> Float {
        self.exponential(x, false)
    }

    /// Exponential minus one, retaining small differences.
    pub fn exp_m1(&mut self, x: &Float) -> Float {
        self.exponential(x, true)
    }

    /// Evaluate before subtraction so cancellation costs only working bits.
    fn exponential(&mut self, x: &Float, minus_one: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return if !x.neg {
                Float::INFINITY
            } else if minus_one {
                -Float::ONE
            } else {
                Float::ZERO
            };
        }
        if x.is_zero() {
            return if minus_one { x.clone() } else { Float::ONE };
        }
        if x.tiny(self) {
            // For |x| < 2^-(p+8), |exp(x) - 1 - x| < x^2 < 2^(2(a+1)) and
            // |exp(x) - 1| < 2|x| < 2^-(p+7) < 2^-(p+1) <= half-step at 1.
            return if minus_one {
                self.near(x, false)
            } else {
                self.near(&Float::ONE, x.neg)
            };
        }
        // For x < -(p + 8), 0 < exp(x) < e^-(p+8) < 2^-(p+8) < 2^-(p+1),
        // strictly below the half-step above -1 (2^-(p+1), or 2^-p if emin = 0).
        if minus_one && x.neg {
            if x.cmp_abs(&Float::from(self.precision() + 8)).is_gt() {
                return self.near(&-Float::ONE, false);
            }
        } else if self.exp_outside_range(x, !x.neg, 0, minus_one) {
            return self.extreme(false, !x.neg);
        }
        if *x == Float::ONE {
            return self.factorial_exp(minus_one);
        }
        self.unary(
            x,
            if minus_one {
                BinaryReal::exp_m1
            } else {
                BinaryReal::exp
            },
        )
    }

    /// Binary splitting for e and e-1. The missing tail after n terms
    /// is below 1/n!, itself below the last working bit by construction.
    fn factorial_exp(&mut self, minus_one: bool) -> Float {
        if self.exact {
            return self.storage();
        }
        let precision = self.precision();
        for bits in self.refinement_bits().filter(|&bits| bits > precision) {
            let mut n = 4usize;
            while n / 2 <= bits / (n / 2).ilog2() as usize {
                n *= 2;
            }
            // n! ≤ n^n, and the sum is less than twice n! before scaling.
            if !Self::fits_bits(n * n.ilog2() as usize + bits + 2) {
                break;
            }
            let (p, s) = crate::math::exp_sum(0, n);
            let mut lower = (s << bits) / p;
            if !minus_one {
                lower += BigUint::ONE << bits;
            }
            let hi = Float::finite(false, &lower + 2u8, -(bits as i64));
            let lo = Float::finite(false, lower, -(bits as i64));
            if let Some(y) = self.agreed(&lo, &hi) {
                return y;
            }
        }
        self.storage()
    }

    /// Two raised to a real power, exact for representable integer powers.
    pub fn exp2(&mut self, x: &Float) -> Float {
        self.pow(&Float::from(2), x)
    }

    /// Natural logarithm.
    pub fn ln(&mut self, x: &Float) -> Float {
        self.logarithm(x, None)
    }

    /// Base-two logarithm, exact for powers of two within precision.
    pub fn log2(&mut self, x: &Float) -> Float {
        self.logarithm(x, Some(&Float::from(2)))
    }

    /// Base-ten logarithm.
    pub fn log10(&mut self, x: &Float) -> Float {
        self.logarithm(x, Some(&Float::from(10)))
    }

    /// Logarithm in a finite positive base other than one.
    /// Rational results use a single context division, including
    /// [`Status::INVALID_OPERATION`] for a repeating binary expansion
    /// in an exact context. Irrational results use the logarithm series.
    pub fn log_base(&mut self, x: &Float, base: &Float) -> Float {
        self.logarithm(x, Some(base))
    }

    /// Keep exact logarithms of powers separate from the series path.
    fn logarithm(&mut self, x: &Float, base: Option<&Float>) -> Float {
        let mut reverse = false;
        if let Some(b) = base {
            if let Some(z) = self.nan(&[x, b]) {
                return z;
            }
            if !b.is_finite() || b.neg || b.is_zero() || *b == Float::ONE {
                return self.invalid();
            }
            reverse = *b < Float::ONE;
        }
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_zero() {
            return Float::INFINITY.with_sign(!reverse);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return Float::INFINITY.with_sign(reverse);
        }
        if *x == Float::ONE {
            return Float::ZERO.with_sign(reverse);
        }
        if base.is_none() && (-1..=0).contains(&x.adjusted()) {
            let delta = x - Float::ONE;
            if !delta.is_finite() {
                return self.storage();
            }
            // For |delta| < 2^-(p+8), |ln(1 + delta) - delta| < delta^2 < 2^(2(a+1)).
            if delta.tiny(self) {
                return self.near(&delta, true);
            }
        }
        if let Some(b) = base {
            if x == b {
                return Float::ONE;
            }
            // With m = 2^-x.adjusted() * x in [1, 2) and |delta| < 2^-(p+8),
            // 0 < |log2(x) - k| = |log2(1 + delta/n)| < 2|delta| < 2^-(p+7).
            // Since k != 0 is an integer, k.exp >= 0 and the nearest other
            // boundary to k is at distance >= max(2^(k.adjusted()-p-1), 2^(etiny-1)) >= 2^-(p+1).
            if *b == Float::from(2) && x.precision() > self.precision() + 8 {
                let mut m = x.clone();
                m.exp -= x.adjusted();
                if let Some((n, delta)) = m.near_integer(self.precision()) {
                    let k = x.adjusted() + n - 1;
                    if k != 0 {
                        return self.near(&Float::from(k), delta.neg);
                    }
                }
            }
            if let Some(r) = BinaryReal::exact_log_ratio(x, b) {
                return self.from_rational(&r);
            }
            let Ok(base) = BinaryReal::from_exact(b.clone()) else {
                return self.invalid();
            };
            return self.unary(x, |a| a.log(base));
        }
        self.unary(x, BinaryReal::ln)
    }

    /// Natural logarithm of one plus x, preserving signed zero.
    pub fn ln_1p(&mut self, x: &Float) -> Float {
        if !x.is_finite() {
            return self.ln(x);
        }
        if x.is_zero() {
            return x.clone();
        }
        if *x == -Float::ONE {
            self.flags |= Status::DIVISION_BY_ZERO;
            return -Float::INFINITY;
        }
        if *x < -Float::ONE {
            return self.invalid();
        }
        if x.tiny(self) {
            return self.near(x, true);
        }
        self.unary(x, BinaryReal::ln_1p)
    }

    /// Power with a signed integer exponent.
    pub fn powi(&mut self, x: &Float, n: i32) -> Float {
        self.pow(x, &Float::from(n))
    }

    /// Real power. Zero to zero and negative bases with nonintegral
    /// exponents signal invalid operation.
    pub fn pow(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(z) = self.nan(&[x, y]) {
            return z;
        }
        if y.is_zero() {
            return if x.is_zero() {
                self.invalid()
            } else {
                Float::ONE
            };
        }
        if x.neg && !x.is_zero() && !y.is_integer() {
            return self.invalid();
        }
        let neg = x.neg && y.exp == 0 && y.is_finite();
        if x.is_zero() || x.is_infinite() {
            return if x.is_zero() == y.neg {
                Float::INFINITY
            } else {
                Float::ZERO
            }
            .with_sign(neg);
        }
        let a = x.abs();
        if a == Float::ONE {
            return Float::ONE.with_sign(neg);
        }
        let grows = (a > Float::ONE) ^ y.neg;
        if y.is_infinite() {
            return if grows { Float::INFINITY } else { Float::ZERO };
        }
        if *y == Float::ONE {
            return self.round(x);
        }
        let delta = if (-1..=0).contains(&a.adjusted()) && a.sig != BigUint::ONE {
            let delta = &a - &Float::ONE;
            if !delta.is_finite() {
                return self.storage();
            }
            Some(delta)
        } else {
            None
        };
        let loss = delta.as_ref().map_or(0, |d| -d.adjusted());
        let log_bound_exp = match a.adjusted() {
            e if e >= 1 => i64::from(e.ilog2()),
            e if e <= -2 => i64::from((-e - 1).ilog2()),
            _ if a.sig == BigUint::ONE => 0, // a = 1/2
            // Between 1/2 and 2, |log2(a)| >= |ln(a)| > |a - 1|/2.
            _ => -loss - 1,
        };
        // |log2(a)| >= 2^log_bound_exp. Compare |y| with the range cutoff
        // scaled by that power of two, without forming a product or power.
        let limit = self.log2_range_limit(grows);
        let mut threshold = Float::finite(false, BigUint::from(limit as u64), -log_bound_exp);
        let order = y.cmp_abs(&threshold);
        if order.is_gt() || (grows && order.is_eq()) {
            return self.extreme(neg, grows);
        }
        if y.is_integer() {
            if let Some(n) = y.integer() {
                let exponent = (i128::from(x.exp) * i128::from(n))
                    .clamp(-2 * i128::from(MAX_EXPONENT), 2 * i128::from(MAX_EXPONENT))
                    as i64;
                if x.sig == BigUint::ONE {
                    return self.finish(neg, BigUint::ONE, exponent, false);
                }
                if n == -1 {
                    return self.div(&Float::ONE, x);
                }
                let limit = (self.precision() * 4).clamp(50_000, Self::MAX_PRECISION);
                if let Ok(count) = usize::try_from(n.unsigned_abs())
                    && count <= limit / x.precision()
                {
                    if !Self::fits_bits(count * x.precision()) {
                        return self.storage();
                    }
                    let sig = num_traits::Pow::pow(&x.sig, count);
                    return if n < 0 {
                        self.div(&Float::ONE, &Float::finite(neg, sig, -exponent))
                    } else {
                        self.finish(neg, sig, exponent, false)
                    };
                }
            }
        } else if *y == Float::from(0.5) {
            return self.sqrt(x);
        } else if let Some(root) = a.dyadic_root(-y.exp) {
            return self.pow(&root, &Float::finite(y.neg, y.sig.clone(), 0));
        }
        if a.sig == BigUint::ONE && !y.is_integer() {
            let power = self.product(&Float::from(a.exp), y);
            // |delta| < 2^-(p+8) implies |2^(n+delta) - 2^n| < 2^(n - p - 8),
            // strictly inside the half-ULP spacing 2^(n - p - 1) below 2^n
            // (and below 2^(etiny - 1) when n <= emin).
            if let Some((n, delta)) = power.near_integer(self.precision()) {
                return self.near(&Float::finite(false, BigUint::ONE, n), delta.neg);
            }
        }
        // Near 1, |ln(a)| < 2^(2 - loss), so |y ln(a)| < 2^-(p+69) and |a^y - 1| < 2^-(p+68).
        // Elsewhere |a.adjusted()| <= MAX_EXPONENT + 2 * MAX_PRECISION - 1 < 2^60, so
        // |ln(a)| < 2^60, |y ln(a)| < 2^-(p+11), and |a^y - 1| < 2^-(p+10) < 2^-(p+1).
        if y.adjusted() - loss < -(self.precision() as i64 + 72) {
            return self.near(&Float::ONE.with_sign(neg), !grows ^ neg);
        }
        let Ok(exponent) = BinaryReal::from_exact(y.clone()) else {
            return self.invalid();
        };
        // Enclose the displacement directly so the available bits describe
        // the small logarithm even when the original base rounds to one.
        // Normalize other bases into [1, 2) and add e ln(2) separately so
        // BinaryReal evaluation never sees an exponent outside MAX_EXPONENT.
        let log = if let Some(d) = delta {
            BinaryReal::from_exact(d).map(BinaryReal::ln_1p)
        } else {
            let e = a.adjusted();
            BinaryReal::from_exact(Float::from(e)).and_then(|k| {
                let shift = k * BinaryReal::from(2).ln();
                if a.sig == BigUint::ONE {
                    Ok(shift)
                } else {
                    let mantissa = Float::finite(false, a.sig.clone(), a.exp - e);
                    BinaryReal::from_exact(mantissa).map(|m| m.ln() + shift)
                }
            })
        };
        let Ok(log) = log else {
            return self.invalid();
        };
        let scaled_log = log * exponent;
        // |log2(a)| < 16 * 2^log_bound_exp, using ln(2) > 1/2 and
        // |ln(a)| <= 2|a - 1| near one. Probe only near the range limit.
        threshold.exp -= 4;
        if !y.cmp_abs(&threshold).is_lt() {
            return self.certified_power(scaled_log, neg, grows);
        }
        let z = scaled_log.exp();
        self.certified(if neg { -z } else { z })
    }

    /// Resolve extreme powers, or enclose the half-exponential and square
    /// its endpoints exactly before rounding to the destination range.
    fn certified_power(&mut self, scaled_log: BinaryReal, neg: bool, grows: bool) -> Float {
        if self.exact {
            return self.storage();
        }
        let mut eval = scaled_log.evaluator();
        let safe = Float::from(MAX_EXPONENT);
        for bits in Self::DEFAULT.refinement_bits() {
            let Ok(work) = Self::new(bits) else {
                break;
            };
            if eval.refine_with(&work).is_err() {
                break;
            }
            if let Some(bounds) = eval.bounds() {
                let (lo, hi) = bounds.as_bounds();
                let (near, far) = if grows { (lo, hi) } else { (hi, lo) };
                if near.neg != grows && self.exp_outside_range(near, grows, 0, false) {
                    return self.extreme(neg, grows);
                }
                // Since ln(2) > 1/2, halving this argument keeps the
                // exponential within the widest normal exponent range.
                // This bound overlaps the extreme-result test.
                if !far.cmp_abs(&safe).is_gt() {
                    let root = (scaled_log / BinaryReal::from(2)).exp();
                    return self.certified_bounds(root, |cx, lo, hi| {
                        if lo < &Float::ZERO {
                            return None;
                        }
                        let lo = cx.product(lo, lo);
                        let hi = cx.product(hi, hi);
                        if neg {
                            cx.agreed(&-hi, &-lo)
                        } else {
                            cx.agreed(&lo, &hi)
                        }
                    });
                }
            }
        }
        self.storage()
    }
}
