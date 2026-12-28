//! Integer-period growth with exact or outward-rounded powers.

use crate::{Context, Decimal, DecimalOperand, MAX_EXPONENT, Rounding, Small, Status};

mod annuity;

/// Leave headroom for growth outside the destination range, including
/// a reciprocal close to the global exponent boundary. Twice these
/// limits still fits an i64 during multiplication.
const fn workspace(p: usize, rounding: Rounding) -> Context {
    Context {
        p,
        emin: -2 * MAX_EXPONENT,
        emax: 2 * MAX_EXPONENT,
        rounding,
        ..Context::DEFAULT
    }
}

/// Reverse the initial rounding at a reciprocal denominator.
fn factor(x: &Decimal, inverse: bool, p: usize, mode: Rounding) -> Decimal {
    let mut cx = workspace(p, mode);
    if inverse {
        let opposite = if mode == Rounding::Floor {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        };
        let denominator = workspace(p, opposite).add(&Decimal::ONE, x);
        cx.div(&Decimal::ONE, &denominator)
    } else {
        cx.add(&Decimal::ONE, x)
    }
}

/// One outward power. For a negative exponent raise the reciprocal
/// to |n| instead of rounding a large positive power first.
fn power(x: &Decimal, mut n: u32, inverse: bool, p: usize, mode: Rounding) -> Decimal {
    let mut cx = workspace(p, mode);
    let mut base = factor(x, inverse, p, mode);
    let mut result = Decimal::ONE;
    while n != 0 {
        if n & 1 != 0 {
            result = cx.mul(&result, &base);
        }
        n >>= 1;
        if n != 0 {
            base = cx.mul(&base, &base);
        }
    }
    result
}

/// Build (1+x)^n exactly when both alignment and growth fit the budget.
/// The result's exponent is nonpositive, so the same bound covers
/// aligning one with this power for the increment or reciprocal.
fn exact_power(x: &Decimal, n: u32, limit: usize) -> Option<Decimal> {
    let span = x.adjusted().max(0) - x.exp.min(0) + 1;
    if span > limit as i64 {
        return None;
    }
    let mut exact = Context::UNLIMITED.with_work_limit(limit);
    let base = exact.add(&Decimal::ONE, x);
    let width = base.precision().max((-base.exp) as usize);
    if n as usize > limit / width {
        return None;
    }
    Some(Decimal::raw(
        false,
        base.coeff.pow(n as usize),
        base.exp * i64::from(n),
    ))
}

impl Context {
    /// Correctly round (1 + x) raised to the signed integer period count n.
    /// The addition uses the original rate, including digits beyond the
    /// context precision. Rates below −1 are invalid, even at n = 0.
    /// At −1 a negative count gives positive infinity with division by
    /// zero. A zero count otherwise gives one, including for quiet NaN.
    ///
    /// Finite context precision, rate digits and working precision are
    /// limited by default to 100,000. An unresolved result gives a quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`]. See [`Self::compound_m1`] for
    /// the growth relative to the initial principal.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(6)?;
    /// let rate = Decimal::new(1, 8);
    /// assert_eq!(cx.compound(&rate, 100_000_000), Decimal::new(271828, 5));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn compound(&mut self, x: &impl DecimalOperand, n: i32) -> Decimal {
        self.growth(&x.as_decimal(), n, false)
    }

    /// Correctly round (1 + x)^n − 1 without rounding the growth factor
    /// first. Domain and limits follow [`Self::compound`]. Zero periods
    /// give positive zero. A zero rate keeps its sign for positive n
    /// and reverses it for negative n.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(6)?;
    /// assert_eq!(cx.compound_m1(&Decimal::new(1, 20), 12), Decimal::new(12,20));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn compound_m1(&mut self, x: &impl DecimalOperand, n: i32) -> Decimal {
        self.growth(&x.as_decimal(), n, true)
    }

    /// Dispatch exceptional, exact, small-rate and bounded cases.
    fn growth(&mut self, x: &Decimal, n: i32, increment: bool) -> Decimal {
        if (n != 0 || x.is_signaling())
            && let Some(nan) = self.nan(&[x])
        {
            return nan;
        }
        if *x < -Decimal::ONE {
            return self.invalid();
        }
        if n == 0 || x.is_zero() {
            return if increment {
                self.round(&Decimal::ZERO.with_sign(n != 0 && (x.neg ^ (n < 0))))
            } else {
                self.round(&Decimal::ONE)
            };
        }
        if *x == -Decimal::ONE || x.is_infinite() {
            if *x == -Decimal::ONE && n < 0 {
                self.raise(Status::DIVISION_BY_ZERO);
                return Decimal::INFINITY;
            }
            return if n > 0 && x.is_infinite() {
                Decimal::INFINITY
            } else if increment {
                self.round(&-Decimal::ONE)
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        if (!self.exact && self.p > self.math_places()) || x.precision() > self.math_places() {
            return self.limit();
        }
        if n == 1 {
            return if increment {
                self.round(x)
            } else {
                self.add(&Decimal::ONE, x)
            };
        }
        let k = n.unsigned_abs();
        if let Some(v) = exact_power(x, k, self.math_places()) {
            if n > 0 {
                return if increment {
                    self.sub(&v, &Decimal::ONE)
                } else {
                    self.round(&v)
                };
            }
            let numerator = if increment {
                let mut exact = Context::UNLIMITED;
                exact.sub(&Decimal::ONE, &v)
            } else {
                Decimal::ONE
            };
            return self.div(&numerator, &v);
        }
        if self.exact {
            return self.limit();
        }

        // For n != 0,1 and |nx| tiny, the increment is strictly
        // between nx and nx + 2(nx)^2. See docs/math/compound.md.
        let linear = x.coeff.mul(&Small(u128::from(k)));
        let width = linear.digits().max(self.p + 2);
        let adjusted = x.exp + linear.digits() as i64 - 1;
        if adjusted < -(width as i64) - 2 {
            let neg = x.neg ^ (n < 0);
            if !increment {
                return self.near(&Decimal::ONE, neg);
            }
            let pad = width - linear.digits();
            let mut q = linear.scale(pad);
            if neg {
                q = q.sub(&Small(1));
            }
            return self.finish(Decimal::raw(neg, q, x.exp - pad as i64), true);
        }

        // Allow initial room for cancellation in the increment.
        let extra = if increment {
            (-adjusted).max(0) as usize
        } else {
            0
        };
        let mut p = (self.p + 16 + extra).min(self.math_places());
        loop {
            let lo = power(x, k, n < 0, p, Rounding::Floor);
            let hi = power(x, k, n < 0, p, Rounding::Ceiling);
            if let Some(result) = self.decide_growth(&lo, &hi, increment, p) {
                return result;
            }
            if p == self.math_places() {
                return self.limit();
            }
            p = (2 * p).min(self.math_places());
        }
    }

    /// Apply the final subtraction in the destination context. Agreement
    /// on both values and flags is supplemented by a check for exactness.
    fn decide_growth(
        &mut self,
        lo: &Decimal,
        hi: &Decimal,
        increment: bool,
        p: usize,
    ) -> Option<Decimal> {
        if !lo.is_zero() && lo.is_finite() && lo.adjusted() > self.emax + 1 {
            return Some(self.overflow(false));
        }
        if hi.is_finite() && (hi.is_zero() || hi.adjusted() < self.etiny() - 1) && !increment {
            return Some(self.extreme(false, false));
        }
        if increment && hi.is_finite() && (hi.is_zero() || hi.adjusted() < -(self.p as i64) - 2) {
            // The strictly positive factor places the increment just
            // above -1, even if its lower bound underflowed to zero.
            return Some(self.near(&-Decimal::ONE, false));
        }
        let round = |c: &mut Self, bound: &Decimal| {
            if increment {
                c.sub(bound, &Decimal::ONE)
            } else {
                c.round(bound)
            }
        };
        if lo == hi {
            return Some(round(self, lo));
        }
        let mut work = *self;
        work.clear_status();
        let a = round(&mut work, lo);
        let flags = work.clear_status();
        let b = round(&mut work, hi);
        if flags != work.status() || !flags.contains(Status::INEXACT) || !a.total_cmp(&b).is_eq() {
            return None;
        }
        let outside = if increment {
            workspace(p, Rounding::Ceiling).add(&a, &Decimal::ONE) < *lo
                || workspace(p, Rounding::Floor).add(&a, &Decimal::ONE) > *hi
        } else {
            a < *lo || a > *hi
        };
        if !outside {
            return None;
        }
        self.raise(flags);
        Some(a)
    }
}
