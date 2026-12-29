//! Correctly rounded hyperbolic functions from exponential bounds.

use super::{quotient, signed_bounds};
use crate::{Context, Decimal, MAX_EXPONENT, Small, Status, math::MATH_PLACES};

/// Which function of the exponential to enclose.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Function {
    /// (z − 1/z)/2
    Sinh,
    /// (z + 1/z)/2
    Cosh,
    /// (z² − 1)/(z² + 1)
    Tanh,
}

/// Change |x| by a positive tail smaller than the input quantum and
/// the unit at p + 2 digits. A nonzero omitted fraction stays strictly
/// inside that unit. For an inward correction to an exact multiple,
/// use the preceding unit. A sticky bit represents the remaining tail.
fn tail(cx: &mut Context, x: &Decimal, inward: bool) -> Decimal {
    let e = x.adjusted() - cx.p as i64 - 1;
    let (mut m, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(e - x.exp, false);
        (q, lost)
    };
    if inward && !lost {
        m = m.sub(&Small(1));
    }
    cx.finish(Decimal::raw(x.neg, m, e), true)
}

/// Apply the monotone tangent map on z ≥ 1. Write z² as n/d with
/// bounded integer operands and round the signed ratio just once.
fn tangent(work: &mut Context, z: Decimal, negative: bool, w: usize) -> Option<Decimal> {
    // Guard the stored exponent before scaling. The separate large-t
    // shortcut keeps the exact exponential below 10^(w+2).
    if z.exp > 2 || z.exp < -(w as i64) {
        return None;
    }
    let square = z.coeff.square();
    let (n, d) = if z.exp >= 0 {
        (square.scale((2 * z.exp) as usize), Small(1))
    } else {
        (square, Small(1).scale((-2 * z.exp) as usize))
    };
    let a = Decimal::raw(negative, n.sub(&d), 0);
    let b = Decimal::raw(false, n.add(&d), 0);
    Some(work.div(&a, &b))
}

/// Round the reciprocal outward before halving both terms exactly.
fn linear(
    work: &mut Context,
    z: Decimal,
    cosine: bool,
    negative: bool,
    upper: bool,
    w: usize,
) -> Option<Decimal> {
    // Reject overly coarse bounds before subtracting exponents.
    // With d ≤ w + 1 the gap |2e + d + w| then fits easily in i64.
    if z.exp.unsigned_abs() > 2 * MAX_EXPONENT as u64 {
        return None;
    }
    // z = m × 10^e. Rounding 10^(d+w) / m leaves at least w
    // significant digits in 1/z, with the exponent kept separately.
    let places = w + z.precision();
    let unit = Small(1).scale(places);
    let reciprocal = quotient(&unit, &z.coeff, false, upper == cosine);
    let a = Decimal::raw(negative, z.coeff.mul(&Small(5)), z.exp - 1);
    let b = Decimal::raw(
        negative,
        reciprocal.mul(&Small(5)),
        -z.exp - places as i64 - 1,
    );
    Some(if cosine {
        work.add(&a, &b)
    } else {
        work.sub(&a, &b)
    })
}

/// Each function increases on z ≥ 1. Negating the odd functions for
/// negative x reverses endpoint order without changing the test.
fn decide(
    mut work: Context,
    x: &Decimal,
    function: Function,
    w: usize,
) -> Option<(Decimal, Status)> {
    let (lo, hi) = signed_bounds(x, w, false)?;
    let cosine = function == Function::Cosh;
    let negative = !cosine && x.neg;
    let mut project = |z: Decimal, upper: bool| {
        work.clear_status();
        let y = if function == Function::Tanh {
            tangent(&mut work, z, negative, w)?
        } else {
            linear(&mut work, z, cosine, negative, upper, w)?
        };
        let flags = work.status();
        if y.is_nan()
            || flags.intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
            || !flags.contains(Status::INEXACT)
        {
            return None;
        }
        Some((y, flags))
    };
    let (a, left) = project(lo, false)?;
    let (b, right) = project(hi, true)?;
    (left == right && a.total_cmp(&b).is_eq()).then_some((a, left))
}

impl Context {
    /// Correctly round the hyperbolic sine in the context's rounding
    /// mode. Signed zero and infinity retain their signs.
    /// See [`Self::sinh_certified_with_limit`] for the work limit.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.sinh_certified(&-Decimal::ONE).to_string(), "-1.176");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sinh_certified(&mut self, x: &Decimal) -> Decimal {
        self.sinh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sinh_certified`], with at most `max_precision` working
    /// decimal places capped at 100,000. Exact products and divisions
    /// can need twice this many digits plus carry space. NaNs, zeros
    /// and infinities bypass the limit. Other inputs need a finite
    /// context precision within the budget. If the rounding and flags
    /// cannot be certified, return a quiet NaN and raise only
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub fn sinh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_hyperbolic(x, Function::Sinh, max_precision)
    }

    /// Correctly round the hyperbolic cosine in the context's rounding
    /// mode. Either zero gives the context-rounded one. Either infinity
    /// gives positive infinity. See [`Self::cosh_certified_with_limit`].
    pub fn cosh_certified(&mut self, x: &Decimal) -> Decimal {
        self.cosh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::cosh_certified`], with the same working budget and
    /// exhaustion behavior as [`Self::sinh_certified_with_limit`].
    pub fn cosh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_hyperbolic(x, Function::Cosh, max_precision)
    }

    /// Correctly round the hyperbolic tangent in the context's rounding
    /// mode. Preserve signed zeros and map infinities to the context-rounded
    /// unit with the input sign.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.tanh_certified(&Decimal::from(100)).to_string(), "0.9999");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn tanh_certified(&mut self, x: &Decimal) -> Decimal {
        self.tanh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::tanh_certified`], with the same working budget and
    /// exhaustion behavior as [`Self::sinh_certified_with_limit`].
    pub fn tanh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_hyperbolic(x, Function::Tanh, max_precision)
    }

    /// Handle exact cases and local inequalities before refinement.
    fn certified_hyperbolic(&mut self, x: &Decimal, function: Function, limit: usize) -> Decimal {
        let cosine = function == Function::Cosh;
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if function == Function::Tanh {
                self.round(&Decimal::ONE.with_sign(x.neg))
            } else {
                Decimal::INFINITY.with_sign(!cosine && x.neg)
            };
        }
        if x.is_zero() {
            return if cosine {
                self.round(&Decimal::ONE)
            } else {
                self.round(x)
            };
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        if function == Function::Tanh {
            // exp(3) > 10, hence 1 − tanh(t) < 2 exp(−2t) < 10^(−p−1).
            let large = Decimal::new(15 * (self.p as i128 + 2), 1);
            if x.cmp_mag(&large).is_ge() {
                return tail(self, &Decimal::ONE.with_sign(x.neg), true);
            }
        } else if x.cmp_mag(&Decimal::from(3 * (self.emax + 2))).is_ge() {
            // Even (z − 1/z)/2 exceeds 10^(emax+1).
            return self.overflow(!cosine && x.neg);
        }
        let a = x.adjusted();
        // For 0 < t < 1/2 the positive tails of cosh(t) and sinh(t)
        // beyond 1 and t are less than t² and t³ respectively.
        if cosine {
            if 2 * (a + 1) < -(self.p as i64) {
                return tail(self, &Decimal::ONE, false);
            }
        } else if 3 * (a + 1) <= x.exp && 3 * (a + 1) < a - self.p as i64 {
            // Integrating tanh² gives 0 < t − tanh(t) < t³/3.
            return tail(self, x, function == Function::Tanh);
        }
        if a <= -(limit as i64) {
            // The exponential's lower endpoint remains exactly one.
            return self.limit();
        }

        let mut w = (self.p + 16 + a.unsigned_abs() as usize).min(limit);
        loop {
            if let Some((z, flags)) = decide(*self, x, function, w) {
                self.raise(flags);
                return z;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
