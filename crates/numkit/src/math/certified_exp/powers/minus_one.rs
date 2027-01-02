//! Directed 2^x − 1 and 10^x − 1, with a separate tiny-argument grid.

use crate::{Context, Decimal, Small, coeff};

/// Construct the exact shifted power or its destination-equivalent prefix.
/// Nonzero integral exponents enter here after the range and storage checks.
fn integer(base: u8, n: i64, p: usize) -> Option<Decimal> {
    let k = n.unsigned_abs();
    if base == 10 {
        // Both signs have k nines. If k > p the first discarded digit
        // alone proves inexactness and puts the tail strictly past half.
        let keep = k.min((p + 1) as u64) as usize;
        let m = Small(1).scale(keep).sub(&Small(1));
        return Some(Decimal::raw(n < 0, m, n.max(0) - keep as i64));
    }
    // At k > 4(p+1), 2^k − 1 has at least p+2 digits and is odd.
    // For a negative exponent, 10^k − 5^k has k digits ending
    // in 5. Retain k = p+1 for the exact halfway decisions.
    if n > 0 && k <= (4 * (p + 1)) as u64 {
        let m = Small(2).pow(k as usize).sub(&Small(1));
        Some(Decimal::raw(false, m, 0))
    } else if n < 0 && k <= (p + 1) as u64 {
        let m = Small(1).scale(k as usize).sub(&Small(5).pow(k as usize));
        Some(Decimal::raw(true, m, n))
    } else {
        None
    }
}

/// Bound the digits of 2^n or 10^n written with the exponent min(n, 0).
const fn power_digits(base: u8, n: i64) -> u64 {
    let k = n.unsigned_abs();
    if base == 2 && n > 0 { k / 3 + 1 } else { k + 1 }
}

/// Subtract one before destination rounding. When one is below the
/// endpoint quantum, bracket the difference with adjacent coefficients.
/// Cap alignment even for a very coarse exponential enclosure.
fn subtract_one(mut y: Decimal, w: usize, up: bool) -> Option<Decimal> {
    if y.is_zero() {
        return Some(-Decimal::ONE);
    }
    if y.exp > 0 {
        if !up {
            y.coeff = y.coeff.sub(&Small(1));
        }
        return Some(y);
    }
    if y.exp < -((4 * w + 32) as i64) {
        return None;
    }
    let unit = Small(1).scale((-y.exp) as usize);
    y.neg = y.coeff < unit;
    y.coeff = if y.neg {
        unit.sub(&y.coeff)
    } else {
        y.coeff.sub(&unit)
    };
    Some(y)
}

/// Enclose exp(t) − 1 for t = x ln(b), retaining relative precision
/// even when x is too small to distinguish exp(t) from one at w places.
fn bounds(x: &Decimal, base: u8, w: usize) -> Option<(Decimal, Decimal)> {
    let a = x.adjusted();
    if a + 3 <= -(w as i64) {
        // |t| < 3·10^(a+1) < 1. The absolute Taylor tail from
        // degree two is at most (e−2)t², so by strict convexity
        // 0 < exp(t)−1−t < t² < 10^(2a+3) <= 10^(a−w).
        let (lo, mut hi) = super::product(x, base, w)?;
        // The retained prefix of x has (a−w−hi.exp)+1 <= w+1 digits.
        let unit = Small(1).scale(usize::try_from(a - w as i64 - hi.exp).ok()?);
        hi.coeff = if hi.neg {
            if hi.coeff <= unit {
                return None;
            }
            hi.coeff.sub(&unit)
        } else {
            hi.coeff.add(&unit)
        };
        return Some((lo, hi));
    }
    let (lo, hi) = super::power_bounds(x, base, w)?;
    Some((subtract_one(lo, w, false)?, subtract_one(hi, w, true)?))
}

impl Context {
    /// Correctly round 2^x − 1 with the caller's rounding mode, preserving
    /// signed zero. Integer exponents are decided exactly. For others the
    /// working places grow until directed bounds decide the result and its
    /// conditions. Exact products and aligned subtractions may use up to
    /// four times these places plus 33 digits.
    ///
    /// An exact context supports only integer exponents. Others give a
    /// quiet NaN and raise only [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(2)?.with_rounding(Rounding::HalfEven);
    /// assert_eq!(cx.exp2m1_certified(&Decimal::from(-3)), Decimal::new(-88, 2));
    /// assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp2m1_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_shifted_power(x, 2)
    }

    /// Correctly round 10^x − 1 with the caller's rounding mode. The
    /// subtraction precedes range checks on the destination. See
    /// [`Self::exp2m1_certified`] for the work.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    /// assert_eq!(cx.exp10m1_certified(&Decimal::from(3)), Decimal::from(999));
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp10m1_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_shifted_power(x, 10)
    }

    /// Eliminate exact results and halfway cases before the agreement test.
    fn certified_shifted_power(&mut self, x: &Decimal, base: u8) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if x.is_zero() {
            return self.round(x);
        }
        if x.is_infinite() {
            return if x.neg {
                self.round(&-Decimal::ONE)
            } else {
                Decimal::INFINITY
            };
        }
        if self.exact {
            if x.adjusted() > 18 || !x.is_integer() {
                return self.limit();
            }
        } else {
            // 2^4 > 10. Allow an extra decade for subtracting one.
            // On the negative side the displacement from −1 is strictly
            // inside half the smaller adjacent spacing, even for p = 1.
            let factor = if base == 10 { 1 } else { 4 };
            if *x >= Decimal::from(factor * (self.exponents().1 + 2)) {
                return self.overflow(false);
            }
            if *x <= Decimal::from(-factor * (self.p as i64 + 2)) {
                return self.near(&-Decimal::ONE, false);
            }
        }
        if x.is_integer() {
            let Ok(n) = i64::try_from(x) else {
                return self.limit();
            };
            // An exact context keeps every digit of the power.
            if self.exact && !coeff::fits(power_digits(base, n)) {
                return self.limit();
            }
            if let Some(y) = integer(base, n, self.p) {
                return self.finish(y, false);
            }
        }
        // Remaining integers discard at least two digits including a
        // nonzero units digit. Other rational exponents give irrational
        // results since the prime 2 occurs only once in either base.
        self.refine_power(x, base, bounds)
    }
}
