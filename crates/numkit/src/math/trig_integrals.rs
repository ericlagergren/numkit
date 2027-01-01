//! Sine and cosine integrals from directed Taylor and oscillatory tails.

use num_integer::Integer;

use super::{certified_log, constants, finer, oscillatory};
use crate::{
    BigInt, BigUint, Context, Decimal, Interval, Operand, Rounding,
    coeff::{fits, ten},
};

/// Bound the magnitude of x / 10^k in units of 10^-w.
fn scaled(x: &Decimal, k: i64, w: usize) -> (BigUint, BigUint) {
    let shift = x.exp - k + w as i64;
    let (n, lost) = if shift < 0 {
        let (q, lost, _) = x.coeff.discard(-shift, false);
        (q.big(), lost)
    } else {
        (x.coeff.scale(shift as usize).big(), false)
    };
    let hi = &n + u8::from(lost);
    (n, hi)
}

/// Strict bounds in units of 10^(k-w). For Si, extract 10^k from
/// the first term, so even a tiny argument retains relative precision.
fn series(x: &Decimal, cosine: bool, k: i64, w: usize) -> Option<(BigInt, BigInt)> {
    let scale = ten(w);
    let (a, b) = scaled(x, k, w);
    let (square_lo, square_hi) = if 2 * (k + 1) <= -(w as i64) {
        // The square is smaller than one unit. Avoid an exponent-sized divisor.
        (BigUint::ZERO, BigUint::from(1u8))
    } else {
        let d = ten((w as i64 - 2 * k) as usize);
        (&a * &a / &d, (&b * &b).div_ceil(&d))
    };
    let (mut lo, mut hi) = if cosine {
        let (l, h) = certified_log::bounds(x, w, false);
        let gamma = constants::euler(w);
        (l + BigInt::from(gamma.lo), h + BigInt::from(gamma.hi))
    } else {
        (BigInt::ZERO, BigInt::ZERO)
    };
    // The magnitude is |x|^n / (n n!), with n even for Ci and odd for Si.
    let (mut n, mut left, mut right) = if cosine {
        (2u64, &square_lo / 4u8, (&square_hi + 3u8) / 4u8)
    } else {
        (1u64, a, b)
    };
    loop {
        let negative = n % 4 >= 2;
        if negative {
            lo -= BigInt::from(right.clone());
            hi -= BigInt::from(left.clone());
        } else {
            lo += BigInt::from(left.clone());
            hi += BigInt::from(right.clone());
        }
        let next = n.checked_add(2)?;
        let monotone = &scale * (u128::from(n + 1) * u128::from(next));
        let divisor = monotone * next;
        left = left * &square_lo * n / &divisor;
        right = (right * &square_hi * n).div_ceil(&divisor);
        n = next;
        if right <= BigUint::from(2u8)
            && square_hi <= &scale * ((u128::from(n) + 1) * (u128::from(n) + 2))
        {
            // Strictly decreasing terms from n onward. The tail lies
            // strictly between zero and the first omitted signed term.
            if negative {
                hi += BigInt::from(right);
            } else {
                lo -= BigInt::from(right);
            }
            return Some((lo, hi));
        }
    }
}

/// Reserve cancellation places before growing the Taylor series. The
/// sum of absolute terms is bounded by e^x < 10^ceil(x), and the
/// reduced sine first term has at most one extra integer digit.
fn taylor(x: &Decimal, cosine: bool, p: usize) -> Option<(Decimal, Decimal)> {
    let extra = if x.adjusted() < 0 {
        0
    } else {
        let mut exact = Context::UNLIMITED;
        usize::try_from(&exact.ceil(x)).ok()?
    };
    let w = p.checked_add(extra)?;
    if w > Context::MAX_PRECISION || !fits(4 * w as u64 + 32) {
        return None;
    }
    let k = if cosine { 0 } else { x.adjusted().min(0) };
    let (lo, hi) = series(x, cosine, k, w)?;
    let at_scale = |n| {
        let mut y = Decimal::from(n);
        y.exp = k - w as i64;
        y
    };
    Some((at_scale(lo), at_scale(hi)))
}

/// At a distant argument, a phase-independent radius sometimes decides
/// Si before the radian argument needs reduction. Otherwise use the
/// phase and the two separately bounded rotated moments.
fn tail(out: &mut Context, x: &Decimal, cosine: bool, p: usize, neg: bool) -> Option<Decimal> {
    let mut work = Context {
        p,
        ..Context::DEFAULT
    };
    let inverse = oscillatory::outward(&mut work, |c| c.div(&Decimal::ONE, x)).ok()?;
    let half_pi = if cosine {
        oscillatory::point(Decimal::ZERO).ok()?
    } else {
        let half_pi = oscillatory::outward(&mut work, Context::frac_pi_2).ok()?;
        if x.adjusted() > p as i64 {
            // The modulus of 1/(1+iG/x) is strictly below one.
            let radius = inverse.as_bounds().1;
            let bound = Interval::new(-radius, radius.clone()).ok()?;
            let (lo, hi) = half_pi.add_with(&bound, &mut work).ok()?.into_bounds();
            if let Some(y) = oscillatory::project(out, lo, hi, neg) {
                return Some(y);
            }
        }
        half_pi
    };
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let (sin_lo, cos_lo) = down.sin_cos_certified(x);
    let (sin_hi, cos_hi) = up.sin_cos_certified(x);
    let sine = Interval::new(sin_lo, sin_hi).ok()?;
    let cos = Interval::new(cos_lo, cos_hi).ok()?;
    let part = oscillatory::components(&inverse, &sine, &cos, false, !cosine, &mut work).ok()?;
    let correction = part.mul_with(&inverse, &mut work).ok()?;
    let (lo, hi) = half_pi.sub_with(&correction, &mut work).ok()?.into_bounds();
    oscillatory::project(out, lo, hi, neg)
}

impl Context {
    /// Sine integral Si(x) = ∫₀ˣ sin(t)/t dt. Preserves signed zeros.
    /// The limits at ±∞ are ±π/2.
    ///
    /// Working digits and the number of terms follow the argument and
    /// requested precision. An exact context or exhausted storage returns
    /// NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.si(&Decimal::ONE).to_string(), "0.9460830704");
    /// assert_eq!(c.ci(&Decimal::ONE).to_string(), "0.3374039229");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn si(&mut self, x: &impl Operand) -> Decimal {
        self.trig_integral(&x.as_decimal(), false)
    }

    /// Real cosine integral Ci(x) = γ + ln(x) + ∫₀ˣ (cos(t)−1)/t dt
    /// for x > 0. Either zero returns negative infinity, as for [`Self::ln`].
    /// Negative inputs raise [`crate::Status::INVALID_OPERATION`]. The limit at
    /// positive infinity is +0. The work limits match [`Self::si`].
    pub fn ci(&mut self, x: &impl Operand) -> Decimal {
        self.trig_integral(&x.as_decimal(), true)
    }

    /// Form an open interval on the decimal grid and retry when
    /// cancellation, the result or its exactness remains undecided.
    fn trig_integral(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if x.is_zero() {
            return if cosine {
                Decimal::NEG_INFINITY
            } else {
                self.round(x)
            };
        }
        if cosine && x.neg {
            return self.invalid();
        }
        if cosine && x.is_infinite() {
            return self.round(&Decimal::ZERO);
        }
        let Some(mut p) = self.places(0) else {
            return self.limit();
        };
        let u = x.abs();
        loop {
            let result = if x.is_infinite() {
                let mut work = Context {
                    p,
                    ..Context::DEFAULT
                };
                oscillatory::outward(&mut work, Context::frac_pi_2)
                    .ok()
                    .and_then(|pi| {
                        let (lo, hi) = pi.into_bounds();
                        oscillatory::project(self, lo, hi, x.neg)
                    })
            } else if u >= Decimal::from(16 * p as u64) {
                if cosine
                    && !(Context {
                        p,
                        ..Context::DEFAULT
                    })
                    .reducible(&u)
                {
                    return self.limit();
                }
                tail(self, &u, cosine, p, x.neg)
            } else {
                let Some((lo, hi)) = taylor(&u, cosine, p) else {
                    return self.limit();
                };
                oscillatory::project(self, lo, hi, x.neg)
            };
            if let Some(y) = result {
                return y;
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
