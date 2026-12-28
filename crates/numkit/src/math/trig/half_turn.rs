//! Guarded trigonometric functions measured in half-turns.

use crate::{Context, Decimal, DecimalOperand, Status};

/// One right angle in half-turns.
const HALF: Decimal = Decimal::new(5, 1);
/// Half a right angle in half-turns.
const QUARTER: Decimal = Decimal::new(25, 2);

impl Context {
    /// Evaluate a nonzero inexact result in a private context. Retry if
    /// the guard digits cannot distinguish a rounded value or midpoint.
    fn turn_eval(&mut self, f: impl Fn(&mut Self) -> Decimal) -> Decimal {
        let first = self.p + 32;
        if self.exact || first > self.math_places().saturating_sub(100) {
            return self.limit();
        }
        for p in [
            first,
            (2 * first).min(self.math_places().saturating_sub(100)),
        ] {
            let mut guard = Self {
                p,
                work_limit: self.work_limit,
                ..Self::DEFAULT
            };
            let z = f(&mut guard);
            if !z.is_finite() || guard.status().contains(Status::INSUFFICIENT_STORAGE) {
                break;
            }
            if z.precision() >= self.p + 16 && self.certain(&z) {
                return self.approximate(z, false);
            }
        }
        self.limit()
    }

    /// The magnitude is strictly on the given side of a simple angle,
    /// closer than half its smaller adjacent spacing at this precision.
    fn turn_near(&mut self, angle: Decimal, neg: bool, below: bool) -> Decimal {
        if self.exact {
            return self.limit();
        }
        self.near(&angle.with_sign(neg), neg ^ below)
    }

    /// Tangent of π times x. Integers give signed zero and half-integers
    /// give signed infinity with division by zero. The sign in both cases
    /// is that of x, reversed for odd integer parts of |x|. Infinite
    /// arguments signal invalid operation. Other results use guard digits.
    pub fn tan_pi(&mut self, x: &impl DecimalOperand) -> Decimal {
        let x = x.as_decimal();
        if let Some(q) = self.nan(&[&x]) {
            return q;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        let odd = x.exp <= 0 && x.coeff.discard(-x.exp, false).0.odd();
        if x.is_integer() {
            return self.round(&Decimal::ZERO.with_sign(x.neg ^ odd));
        }
        // Take the fractional part exactly before multiplying by π.
        let places = (-x.exp).min(x.precision() as i64) as usize;
        let mut f = Decimal::raw(false, x.coeff.low(places), x.exp);
        if f == HALF {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(x.neg ^ odd);
        }
        let mut exact = Self::UNLIMITED;
        let neg = x.neg ^ (f > HALF);
        if f > HALF {
            f = exact.sub(&Decimal::ONE, &f);
            if !f.is_finite() || f.is_zero() {
                return self.limit();
            }
        }
        if f == QUARTER {
            return self.round(&Decimal::ONE.with_sign(neg));
        }
        if f.adjusted() == -1 {
            let d = exact.sub(&f, &QUARTER);
            if d.adjusted() < -(self.p as i64 + 8) {
                return self.turn_near(Decimal::ONE, neg, d.neg);
            }
        }
        if f.adjusted() < -(self.p as i64 + 40) {
            // Keep extreme exponents out of the intermediate product.
            // The relative correction in tan(πf)/(πf) is O(f²).
            return self.turn_eval(|w| {
                let pi = w.pi();
                let mut z = w.mul(&pi, &Self::mantissa(&f)).with_sign(neg);
                z.exp += f.adjusted();
                z
            });
        }
        self.turn_eval(|w| {
            let s = w.sin_pi(&f);
            let c = w.cos_pi(&f);
            w.div(&s, &c).with_sign(neg)
        })
    }

    /// Normalized sinc, sin(πx)/(πx), with the removable singularity set
    /// to one. Nonzero integers give positive zero. Infinite arguments
    /// signal invalid operation. Other results use guard digits.
    pub fn sinc_pi(&mut self, x: &impl DecimalOperand) -> Decimal {
        let x = x.as_decimal();
        if let Some(q) = self.nan(&[&x]) {
            return q;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(&Decimal::ONE);
        }
        if x.is_integer() {
            return self.round(&Decimal::ZERO);
        }
        if 2 * x.adjusted() < -(self.p as i64 + 8) {
            // 0 < 1 − sinc(x) < 2 x².
            return self.turn_near(Decimal::ONE, false, true);
        }
        if x.precision() > self.p + 8
            && let Some(z) = self.sinc_near_integer(&x)
        {
            return z;
        }
        self.turn_eval(|w| {
            let s = w.sin_pi(x.as_ref());
            let pi = w.pi();
            let angle = w.mul(&pi, x.as_ref());
            w.div(&s, &angle)
        })
    }

    /// For |x| = k + d, k ≥ 1, the magnitude relative to |d|/k is
    /// sinc(d)/(1+d/k). If k|d| < 0.1 then 2d² < |d|/k and the linear
    /// correction dominates. Keep its direction at an exact boundary.
    fn sinc_near_integer(&mut self, x: &Decimal) -> Option<Decimal> {
        let mut exact = Self::UNLIMITED;
        let a = x.abs();
        let k = exact.integral_value(&a);
        if k.is_zero() {
            return None;
        }
        let d = exact.sub(&a, &k);
        if !d.is_finite()
            || d.is_zero()
            || d.adjusted() >= -(self.p as i64 + 8)
            || k.adjusted() + d.adjusted() > -3
        {
            return None;
        }
        let mut guard = Self {
            p: self.p + 2,
            ..Self::DEFAULT
        };
        let q = guard.div(&d.abs(), &k);
        if !q.is_finite() || guard.status().contains(Status::INEXACT) {
            return None;
        }
        Some(self.turn_near(q, k.coeff.odd() ^ d.neg, !d.neg))
    }

    /// Principal inverse sine divided by π, in [−½, ½]. Both signs of
    /// zero are preserved. Magnitudes above one signal invalid operation.
    /// Inexact results use guard digits.
    pub fn asin_pi(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.inverse_turn(&x.as_decimal(), false)
    }

    /// Principal inverse cosine divided by π, in [0, 1]. Magnitudes
    /// above one signal invalid operation. Inexact results use guard digits.
    pub fn acos_pi(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.inverse_turn(&x.as_decimal(), true)
    }

    /// Avoid cancellation in acos(1−d) by evaluating 2 asin(sqrt(d/2)).
    fn inverse_turn(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(q) = self.nan(&[x]) {
            return q;
        }
        let a = x.abs();
        if a > Decimal::ONE {
            return self.invalid();
        }
        if x.is_zero() {
            return if cosine {
                self.round(&HALF)
            } else {
                self.round(x)
            };
        }
        if a == Decimal::ONE {
            return self.round(&if cosine {
                if x.neg { Decimal::ONE } else { Decimal::ZERO }
            } else {
                HALF.with_sign(x.neg)
            });
        }
        let tiny = -(self.p as i64 + 40);
        if x.adjusted() < tiny {
            return if cosine {
                self.turn_near(HALF, false, !x.neg)
            } else {
                self.small_turn(x, &Decimal::ONE)
            };
        }
        if a > HALF {
            let mut exact = Self::UNLIMITED;
            let d = exact.sub(&Decimal::ONE, &a);
            if !d.is_finite() || d.is_zero() {
                return self.limit();
            }
            if d.adjusted() < 2 * tiny {
                if !cosine {
                    return self.turn_near(HALF, x.neg, true);
                }
                if x.neg {
                    return self.turn_near(Decimal::ONE, false, true);
                }
            }
            return self.turn_eval(|w| {
                let half = w.mul(&d, &HALF);
                let t = w.sqrt(&half);
                let angle = w.asin(&t);
                let pi = w.pi();
                let h = w.div(&angle, &pi);
                let acute = w.add(&h, &h);
                if !cosine {
                    w.sub(&HALF, &acute).with_sign(x.neg)
                } else if x.neg {
                    w.sub(&Decimal::ONE, &acute)
                } else {
                    acute
                }
            });
        }
        self.turn_eval(|w| {
            let angle = if cosine { w.acos(x) } else { w.asin(x) };
            let pi = w.pi();
            w.div(&angle, &pi)
        })
    }

    /// Principal inverse tangent divided by π. Infinities give ±½.
    /// Inexact results use guard digits.
    pub fn atan_pi(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.atan2_pi(x, &Decimal::ONE)
    }

    /// Polar angle divided by π, in [−1, 1]. Signed zeros distinguish
    /// the two sides of the negative axis. Axes and diagonals, including
    /// infinite arguments, round directly from exact fractions. Other
    /// results use guard digits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::DEFAULT;
    /// let angle = cx.atan2_pi(&Decimal::ONE, &-Decimal::ONE);
    /// assert_eq!(angle, Decimal::new(75, 2));
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan2_pi(&mut self, y: &impl DecimalOperand, x: &impl DecimalOperand) -> Decimal {
        let (y, x) = (y.as_decimal(), x.as_decimal());
        if let Some(q) = self.nan(&[&y, &x]) {
            return q;
        }
        if y.is_zero() || (x.is_infinite() && y.is_finite()) {
            let axis = if x.neg { Decimal::ONE } else { Decimal::ZERO };
            return self.round(&axis.with_sign(y.neg));
        }
        if x.is_zero() || (y.is_infinite() && x.is_finite()) {
            return self.round(&HALF.with_sign(y.neg));
        }
        let diagonal = if x.neg { Decimal::new(75, 2) } else { QUARTER };
        let (mut a, mut b) = (y.abs(), x.abs());
        if a == b {
            return self.round(&diagonal.with_sign(y.neg));
        }
        let gap = a.adjusted() - b.adjusted();
        let large = self.p as i64 + 40;
        if gap > large {
            return self.turn_near(HALF, y.neg, !x.neg);
        }
        if gap < -large {
            return if x.neg {
                self.turn_near(Decimal::ONE, y.neg, true)
            } else {
                self.small_turn(&y, &x)
            };
        }
        if gap.abs() <= 1 {
            // Normalize both operands together to retain the relative
            // difference even at the smallest supported exponent.
            let e = b.adjusted();
            a.exp -= e;
            b.exp -= e;
            let mut guard = Self::DEFAULT;
            let d = guard.sub(&a, &b);
            if d.is_finite() && !d.is_zero() && d.adjusted() < -large {
                return self.turn_near(diagonal, y.neg, (a < b) ^ x.neg);
            }
        }
        self.turn_eval(|w| {
            let angle = w.atan2(y.as_ref(), x.as_ref());
            let pi = w.pi();
            w.div(&angle, &pi)
        })
    }

    /// For tiny ratios both atan and asin differ from the argument by
    /// O(t³). Keep the decade outside the division through final rounding.
    fn small_turn(&mut self, y: &Decimal, x: &Decimal) -> Decimal {
        self.turn_eval(|w| {
            let t = w.div(&Self::mantissa(y), &Self::mantissa(x));
            let pi = w.pi();
            let mut z = w.div(&t, &pi).with_sign(y.neg);
            z.exp += y.adjusted() - x.adjusted();
            z
        })
    }
}
