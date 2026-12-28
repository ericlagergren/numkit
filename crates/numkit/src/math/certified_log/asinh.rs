//! Directed inverse hyperbolic functions using scaled logarithm arguments.
//! See docs/math/certified-inverse-hyperbolic.md.

use super::{super::MATH_PLACES, bounds, rounded};
use crate::{BigInt, BigUint, Context, Decimal, Small, Status, coeff::ten};

/// Which principal real inverse to enclose.
#[derive(Clone, Copy, PartialEq)]
enum Inverse {
    /// asinh, odd on the real line.
    Sine,
    /// acosh, increasing on [1,∞).
    Cosine,
    /// atanh, odd between the poles at −1 and +1.
    Tangent,
}

/// Enclose 10^w |x| / 10^k for k = max(adj(x), 0). Keep at most
/// w+1 digits, using discarded digits only to round up.
fn mantissa(x: &Decimal, k: i64, w: usize) -> (BigUint, BigUint) {
    let shift = x.exp - k + w as i64;
    let (lo, tail) = if shift < 0 {
        let (head, tail, _) = x.coeff.discard(-shift, false);
        (head.big(), tail)
    } else {
        (x.coeff.scale(shift as usize).big(), false)
    };
    let hi = &lo + u8::from(tail);
    (lo, hi)
}

/// Enclose ln on [lo/B, hi/B] with 0 < lo ≤ hi and B = 10^w.
/// The result uses the same decimal scale.
fn logarithm(lo: BigUint, hi: BigUint, w: usize) -> (BigInt, BigInt) {
    let evaluate = |v: BigUint| bounds(&Decimal::raw(false, v.into(), -(w as i64)), w, false);
    let single = lo == hi;
    let (lower, upper) = evaluate(lo);
    if single {
        (lower, upper)
    } else {
        (lower, evaluate(hi).1)
    }
}

/// With m = |x| / 10^k and v = 10^-k, the result is
/// k ln(10) + ln(m + √(m² ± v²)). The logarithm argument is at
/// least one. Neither the square nor the scale grows with k.
fn radical(x: &Decimal, cosine: bool, w: usize) -> (BigInt, BigInt) {
    let k = x.adjusted().max(0);
    let (a, b) = mantissa(x, k, w);
    // Enclose (Bv)² directly. No power with a large exponent is built.
    let (vl, vh) = if k > w as i64 {
        (BigUint::ZERO, BigUint::from(1u8))
    } else {
        let v = ten(2 * (w - k as usize));
        (v.clone(), v)
    };
    let (low, high) = if cosine {
        // Here m ≥ 1, so a ≥ B and both subtractions are safe.
        (&a * &a - vh, &b * &b - vl)
    } else {
        (&a * &a + vl, &b * &b + vh)
    };
    let root = high.sqrt();
    let ceil = &root + u8::from(&root * &root < high);
    let (mut lo, mut hi) = logarithm(a + low.sqrt(), b + ceil, w);
    if k != 0 {
        // Keep the scale separate even if twice the input would
        // exceed the largest stored exponent.
        let (l, h) = bounds(&Decimal::from(10), w, false);
        lo += l * k;
        hi += h * k;
    }
    (lo, hi)
}

/// Enclose atanh(|x|) as a difference of logs. A zero lower argument
/// is a request for more places, even when the input is close to a pole.
fn tangent(x: &Decimal, w: usize) -> Option<(BigInt, BigInt)> {
    let (a, b) = mantissa(x, 0, w);
    let scale = ten(w);
    if b >= scale {
        return None;
    }
    let (pl, ph) = logarithm(&scale + &a, &scale + &b, w);
    let (ql, qh) = logarithm(&scale - b, &scale - a, w);
    // Arithmetic shifts give the floor on either sign.
    Some(((pl - qh) >> 1usize, -((ql - ph) >> 1usize)))
}

/// For 0 < u < 1/2 the asinh displacement inward and the atanh
/// displacement outward are both strictly between 0 and u³. Require
/// u³ below one input quantum and the grid at p+2 digits. A nonzero
/// tail then stays in the same open cell in either direction.
fn tiny(cx: &mut Context, x: &Decimal, inward: bool) -> Option<Decimal> {
    let a = x.adjusted();
    let e = a - cx.p as i64 - 1;
    if 3 * (i128::from(a) + 1) > i128::from(x.exp.min(e)) {
        return None;
    }
    let (q, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(e - x.exp, false);
        (q, lost)
    };
    let m = if inward && !lost { q.sub(&Small(1)) } else { q };
    Some(cx.finish(Decimal::raw(x.neg, m, e), true))
}

impl Context {
    /// Correctly round the inverse hyperbolic sine. Signed zeros pass
    /// through destination rounding and infinities retain their sign.
    /// See [`Self::asinh_certified_with_limit`] for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.asinh_certified(&Decimal::ONE).to_string(), "0.88137");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn asinh_certified(&mut self, x: &Decimal) -> Decimal {
        self.asinh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::asinh_certified`], limiting working decimal places
    /// to `max_precision`, capped at 100,000. Special and exact answers
    /// bypass the budget. Other inputs need finite precision within the
    /// budget. If the answer or its conditions cannot be certified,
    /// return a quiet NaN and add only [`Status::INSUFFICIENT_STORAGE`].
    pub fn asinh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certify_inverse(x, Inverse::Sine, max_precision)
    }

    /// Correctly round the principal inverse hyperbolic cosine for x ≥ 1.
    /// At one return positive zero with destination clamping.
    /// See [`Self::acosh_certified_with_limit`] for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.acosh_certified(&Decimal::from(2)).to_string(), "1.3170");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn acosh_certified(&mut self, x: &Decimal) -> Decimal {
        self.acosh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::acosh_certified`], using the budget and failure rules
    /// of [`Self::asinh_certified_with_limit`]. Near one the budget may
    /// have to reach the first nonzero fractional digit.
    pub fn acosh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certify_inverse(x, Inverse::Cosine, max_precision)
    }

    /// Correctly round the inverse hyperbolic tangent for |x| < 1.
    /// At ±1 return the corresponding signed infinity and raise
    /// [`Status::DIVISION_BY_ZERO`]. Larger magnitudes are invalid.
    /// See [`Self::atanh_certified_with_limit`] for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(5)?;
    /// assert_eq!(cx.atanh_certified(&Decimal::new(5, 1)).to_string(), "0.54931");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atanh_certified(&mut self, x: &Decimal) -> Decimal {
        self.atanh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::atanh_certified`], using the budget and failure rules
    /// of [`Self::asinh_certified_with_limit`]. An unresolved distance to
    /// a pole at this budget signals insufficient storage.
    pub fn atanh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certify_inverse(x, Inverse::Tangent, max_precision)
    }

    /// Apply the exact domain tests before truncation and sign restoration.
    fn certify_inverse(&mut self, x: &Decimal, op: Inverse, limit: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if op == Inverse::Cosine {
            if x < &Decimal::ONE {
                return self.invalid();
            }
            if *x == Decimal::ONE {
                return self.round(&Decimal::ZERO);
            }
        }
        if op == Inverse::Tangent {
            let side = x.cmp_mag(&Decimal::ONE);
            if side.is_gt() {
                return self.invalid();
            }
            if side.is_eq() {
                self.raise(Status::DIVISION_BY_ZERO);
                return Decimal::INFINITY.with_sign(x.neg);
            }
        }
        if x.is_infinite() || x.is_zero() {
            return self.round(x);
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let mut w = self.p + 16;
        if x.adjusted() < 0 {
            if let Some(y) = tiny(self, x, op == Inverse::Sine) {
                return y;
            }
            let loss = x.adjusted().unsigned_abs();
            if loss > limit as u64 {
                return self.limit();
            }
            w += loss as usize;
        }
        w = w.min(limit);
        loop {
            let range = match op {
                Inverse::Tangent => tangent(x, w),
                _ => Some(radical(x, op == Inverse::Cosine, w)),
            };
            if let Some((lo, hi)) = range {
                let (lo, hi) = if x.neg { (-hi, -lo) } else { (lo, hi) };
                let (a, left) = rounded(*self, lo, w);
                let (b, right) = rounded(*self, hi, w);
                if left == right
                    && left.contains(Status::INEXACT)
                    && !left.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
                    && a.total_cmp(&b).is_eq()
                {
                    self.raise(left);
                    return a;
                }
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
