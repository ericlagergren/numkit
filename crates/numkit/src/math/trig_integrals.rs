//! Sine and cosine integrals from bounded alternating Taylor series.

use num_integer::Integer;

use super::{certified_log, constants};
use crate::{BigInt, BigUint, Context, Decimal, DecimalOperand, Status, coeff::ten};

/// Maximum requested significant digits for an inexact result.
const PRECISION: usize = 512;
/// Maximum fractional places, after taking the decimal exponent out of Si.
const PLACES: usize = 1024;
/// Maximum number of series terms in one attempt.
const TERMS: usize = 2048;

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
    for _ in 0..TERMS {
        let negative = n % 4 >= 2;
        if negative {
            lo -= BigInt::from(right.clone());
            hi -= BigInt::from(left.clone());
        } else {
            lo += BigInt::from(left.clone());
            hi += BigInt::from(right.clone());
        }
        let divisor = &scale * ((n + 1) * (n + 2).pow(2));
        left = left * &square_lo * n / &divisor;
        right = (right * &square_hi * n).div_ceil(&divisor);
        n += 2;
        if right <= BigUint::from(2u8) && square_hi <= &scale * ((n + 1) * (n + 2)) {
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
    None
}

impl Context {
    /// Sine integral Si(x) = ∫₀ˣ sin(t)/t dt. Preserves signed zeros.
    /// The limits at ±∞ are ±π/2.
    ///
    /// Finite arguments require |x| ≤ 128. Inexact results require a
    /// precision of 1 to 512 digits. An exceeded limit or undecided
    /// rounding returns NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.si(&Decimal::ONE).to_string(), "0.9460830704");
    /// assert_eq!(c.ci(&Decimal::ONE).to_string(), "0.3374039229");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn si(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.trig_integral(&x.as_decimal(), false)
    }

    /// Real cosine integral Ci(x) = γ + ln(x) + ∫₀ˣ (cos(t)−1)/t dt
    /// for x > 0. Either zero returns negative infinity, as for [`Self::ln`].
    /// Negative inputs raise [`Status::INVALID_OPERATION`]. The limit at
    /// positive infinity is +0. The work limits match [`Self::si`].
    pub fn ci(&mut self, x: &impl DecimalOperand) -> Decimal {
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
        if self.exact || self.p > PRECISION || (x.is_finite() && x.abs() > Decimal::from(128)) {
            return self.limit();
        }
        let k = if cosine || x.is_infinite() {
            0
        } else {
            x.adjusted()
        };
        let mut w = self.p + 32;
        loop {
            let (a, b) = if x.is_infinite() {
                let pi = constants::circle(w, 1, 2);
                (BigInt::from(pi.lo), BigInt::from(pi.hi))
            } else if let Some(bounds) = series(x, cosine, k, w) {
                bounds
            } else {
                return self.limit();
            };
            let (a, b) = if x.neg { (-b, -a) } else { (a, b) };
            if a > BigInt::ZERO || b < BigInt::ZERO {
                let endpoint = |n| {
                    let mut y = Decimal::from(n);
                    y.exp = k - w as i64;
                    y
                };
                let lo = endpoint(a);
                let hi = endpoint(b);
                // Take the one-sided rounding limits from the interior.
                // This preserves strict corrections such as Si(x) < x
                // even if x³ is beyond the working exponent range.
                let round = |v, upper| {
                    let mut c = *self;
                    c.clear_status();
                    let y = c.near(v, upper);
                    (y, c.status())
                };
                let (y, flags) = round(&lo, false);
                let (z, other) = round(&hi, true);
                if (y <= lo || y >= hi)
                    && y.total_cmp(&z).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return y;
                }
            }
            if w == PLACES {
                return self.limit();
            }
            w = (2 * w).min(PLACES);
        }
    }
}
