//! Principal inverse sine and cosine via the complementary coordinate.

use super::{Context, Float, Rounding, polar};

/// For 0 < |x| < 1, bound sqrt(1−x²) without rounding x² first.
fn complement(x: &Float, mut c: Context) -> Float {
    let square = c.fma(x, &-x, &Float::ONE);
    c.sqrt(&square)
}

impl Context {
    /// Inverse sine divided by π, preserving both signs of zero.
    /// Values outside [−1,1] are invalid. At ±1/2 the repeating
    /// quotient follows [`Self::div`]. Other non-rational results
    /// need a finite precision and room to refine the enclosure.
    /// Exhaustion returns NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::UNLIMITED;
    /// assert_eq!(c.asin_pi(&-Float::ONE), Float::from(-0.5));
    /// ```
    pub fn asin_pi(&mut self, x: &Float) -> Float {
        self.arc_pi(x, false)
    }

    /// Inverse cosine divided by π in `[0, 1]`. Return +0 at +1,
    /// one at −1 and a half at either zero. Domain and work limits
    /// follow [`Self::asin_pi`].
    pub fn acos_pi(&mut self, x: &Float) -> Float {
        self.arc_pi(x, true)
    }

    /// Remove all rational answers before applying the polar reduction.
    fn arc_pi(&mut self, x: &Float, cosine: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        let side = x.cmp_abs(&Float::ONE);
        if side.is_gt() {
            return self.invalid();
        }
        let half = Float::from(0.5);
        if x.is_zero() {
            return if cosine { self.round(&half) } else { x.clone() };
        }
        if side.is_eq() {
            return if cosine {
                if x.neg { Float::ONE } else { Float::ZERO }
            } else {
                self.round(&half.with_sign(x.neg))
            };
        }
        if x.cmp_abs(&half).is_eq() {
            return if cosine {
                self.div(&Float::from(if x.neg { 2 } else { 1 }), &Float::from(3))
            } else {
                self.div(&Float::ONE.with_sign(x.neg), &Float::from(6))
            };
        }
        if self.exact || !Self::fits_bits(2 * x.precision() + 1) {
            return self.storage();
        }
        self.refine_inverse_turn(|work, pi| {
            let lo = complement(x, work.with_rounding(Rounding::Floor));
            let hi = complement(x, work.with_rounding(Rounding::Ceiling));
            if lo <= Float::ZERO || !lo.is_finite() || !hi.is_finite() {
                return None;
            }
            // For variable r, atan2(x,r) has derivative sign −sign(x),
            // whereas atan2(r,x) has derivative sign(x).
            let (left, right) = if x.neg == cosine { (hi, lo) } else { (lo, hi) };
            let angle = |r| {
                if cosine {
                    polar(r, x, work, pi)
                } else {
                    polar(x, r, work, pi)
                }
            };
            let (a, _) = angle(&left)?;
            let (_, b) = angle(&right)?;
            Some((a, b))
        })
    }
}
