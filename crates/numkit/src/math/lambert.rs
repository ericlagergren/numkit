//! Real branches of w exp(w) = x. Newton proposes a candidate. A separate
//! monotonicity check with directed exponentials decides whether to return it.

use crate::{Context, Decimal, Operand, Rounding, Small, Status};

/// Requested digits, working digits and Newton steps per attempt.
const PRECISION: usize = WORK - 64;
/// Allow extra digits when the derivative approaches zero at the branch point.
const WORK: usize = Context::MAX_PRECISION;
/// Bound the work of the certified exponential at every trial precision.
const EXP_PLACES: usize = Context::MAX_PRECISION;
/// A Newton step outside the working bracket is replaced by bisection.
const STEPS: usize = usize::BITS as usize;

/// Solve for the positive magnitude t of w. For the negative branches
/// t exp(−t) is increasing up to one and decreasing thereafter.
struct Problem<'a> {
    /// Absolute input, strictly positive and finite.
    u: &'a Decimal,
    /// Whether w has negative sign.
    negative: bool,
    /// Whether t belongs to the decreasing branch.
    lower: bool,
}

impl Problem<'_> {
    /// Select an initial bracket and seed. Direct residuals are safe for
    /// small magnitudes. For large roots use ln(t) ± t = ln(u), keeping
    /// all Newton iterates away from exponential overflow and underflow.
    fn solve(&self, c: &mut Context, distance: Option<Decimal>, digits: i64) -> Option<Decimal> {
        let one = Decimal::ONE;
        let two = Decimal::from(2);
        let four = Decimal::from(4);
        let (mut lo, mut hi, mut t, log) = if let Some(d) = distance {
            if self.lower {
                (one.clone(), four, c.add(&one, &d), None)
            } else {
                (Decimal::ZERO, one.clone(), c.sub(&one, &d), None)
            }
        } else if self.lower {
            // u < 1/4, A = −ln(u) > 1. Since ln(t) < t/2, t < 2A.
            let a = -c.ln(self.u);
            let log_a = c.ln(&a);
            (one.clone(), c.mul(&a, &two), c.add(&a, &log_a), Some(-a))
        } else if self.u > &four {
            // ln(u) > 1 implies 1 < t < ln(u).
            let a = c.ln(self.u);
            (one.clone(), a.clone(), a.clone(), Some(a))
        } else {
            let seed = if self.u < &one {
                self.u.clone()
            } else {
                one.clone()
            };
            let high = if self.negative {
                one.clone()
            } else {
                self.u.clone()
            };
            (Decimal::ZERO, high, seed, None)
        };

        for _ in 0..STEPS {
            let w = t.clone().with_sign(self.negative);
            let slope = c.add(&one, &w);
            let residual = if let Some(l) = &log {
                let log_t = c.ln(&t);
                let v = c.add(&log_t, &w);
                c.sub(&v, l)
            } else {
                // Divide both f and f' by exp(w) before the Newton step.
                let exp = c.exp(&(-w));
                c.fma(&(-self.u), &exp, &t)
            };
            if !residual.is_finite() || slope.is_zero() {
                return None;
            }
            let step = if log.is_some() {
                c.mul_div(&residual, &t, &slope)
            } else {
                c.div(&residual, &slope)
            };
            if step.is_zero() || step.adjusted() < t.adjusted() - digits - 2 {
                return Some(t);
            }
            if residual.neg != self.lower {
                lo = t.clone();
            } else {
                hi = t.clone();
            }
            let next = c.sub(&t, &step);
            t = if next > lo && next < hi {
                next
            } else {
                let sum = c.add(&lo, &hi);
                c.div(&sum, &two)
            };
        }
        None
    }

    /// Bound t exp(±t) without rounding the product. For t ≥ 10^18, an
    /// exponential can leave Decimal's range even if its product is needed.
    /// Evaluate exp(±t/4) and square its directed bound twice. The factor
    /// 1/4 and all three products are exact; only the comparison sees them.
    fn bound(&self, t: &Decimal, c: &Context, up: bool) -> Option<Decimal> {
        let mut cx = c.with_rounding(if up {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        });
        let mut x = t.clone().with_sign(self.negative);
        let split = t.adjusted() >= 18;
        if split {
            x = cx.product(&x, &Decimal::new(25, 2));
        }
        let mut e = cx.exp_certified_with_limit(&x, EXP_PLACES);
        if !e.is_finite() || e.is_zero() {
            return None;
        }
        if split {
            e = cx.product(&e, &e);
            e = cx.product(&e, &e);
        }
        Some(cx.product(t, &e))
    }

    /// Check both sides of a fresh interval independently of the decisions
    /// made during iteration. Only publish a value when its representation
    /// and the destination flags agree at both endpoints.
    fn verify(
        &self,
        c: &mut Context,
        target: &mut Context,
        t: &Decimal,
        digits: i64,
    ) -> Option<Decimal> {
        let radius = Decimal::raw(false, Small(1), t.adjusted() - digits);
        let a = c.sub(t, &radius);
        let b = c.add(t, &radius);
        if a <= Decimal::ZERO
            || (self.lower && a < Decimal::ONE)
            || (self.negative && !self.lower && b > Decimal::ONE)
        {
            return None;
        }
        let (low, high) = if self.lower { (&b, &a) } else { (&a, &b) };
        if self.bound(low, c, true)? > *self.u || self.bound(high, c, false)? < *self.u {
            return None;
        }
        let mut out = *target;
        out.clear_status();
        let left = out.round(&a.with_sign(self.negative));
        let flags = out.clear_status();
        let right = out.round(&b.with_sign(self.negative));
        if flags.contains(Status::INEXACT)
            && flags == out.status()
            && left.total_cmp(&right).is_eq()
        {
            target.raise(flags);
            Some(left)
        } else {
            None
        }
    }
}

impl Context {
    /// Principal real Lambert W, the solution of `w exp(w) = x` with w ≥ −1.
    /// Both signs of zero are preserved. Positive infinity maps to itself.
    ///
    /// Inputs below −1/e signal [`Status::INVALID_OPERATION`]. Nonzero
    /// finite inputs require a finite precision. A work
    /// limit or undecided rounding returns NaN and signals
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.lambert_w0(&Decimal::ONE).to_string(), "0.5671432904");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn lambert_w0(&mut self, x: &impl Operand) -> Decimal {
        self.lambert(&x.as_decimal(), false)
    }

    /// Lower real Lambert W, the solution of `w exp(w) = x` with w ≤ −1.
    /// The domain is [−1/e, 0). Either signed zero returns the limiting
    /// negative infinity with [`Status::DIVISION_BY_ZERO`]. Other inputs
    /// outside the domain signal [`Status::INVALID_OPERATION`]. The same
    /// precision and work limits apply as for [`Self::lambert_w0`].
    pub fn lambert_wm1(&mut self, x: &impl Operand) -> Decimal {
        self.lambert(&x.as_decimal(), true)
    }

    /// Select a real branch and increase precision only for an undecided
    /// domain, a flat derivative or an unresolved destination rounding.
    fn lambert(&mut self, x: &Decimal, lower: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            if lower {
                self.raise(Status::DIVISION_BY_ZERO);
                return Decimal::NEG_INFINITY;
            }
            return self.round(x);
        }
        if (lower && !x.neg) || x < &Decimal::new(-5, 1) {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY;
        }
        let u = x.abs();
        let problem = Problem {
            u: &u,
            negative: x.neg,
            lower,
        };
        let mut p = if self.exact {
            48
        } else {
            self.p.min(PRECISION) + 48
        };
        loop {
            let mut c = Self { p, ..Self::DEFAULT };
            let mut distance = None;
            let mut digits = p as i64 - 20;
            if x.neg && u >= Decimal::new(25, 2) {
                // 1/4 < 1/e < 1/2. Distinguish close decimal inputs
                // with directed bounds, never a stored rounded constant.
                let mut down = c.with_rounding(Rounding::Floor);
                let cut = down.exp_certified_with_limit(&(-Decimal::ONE), EXP_PLACES);
                if !cut.is_finite() {
                    return self.limit();
                }
                if u >= down.next_plus(&cut) {
                    return self.invalid();
                }
                // At w = -1+d, integrate t exp(-1+t) from 0 to d.
                // For |d| <= 1 this gives w exp(w)+1/e >= d²/16.
                // A smaller gap than 1/16 puts both branches inside
                // that neighborhood by monotonicity. For decimal u
                // the gap is strictly positive even when u == cut.
                if !self.exact && u <= cut {
                    let mut up = c.with_rounding(Rounding::Ceiling);
                    let gap_max = up.sub(&down.next_plus(&cut), &u);
                    if gap_max.is_finite() && gap_max.adjusted() < -2 * (self.p as i64 + 4) {
                        return self.near(&-Decimal::ONE, lower);
                    }
                }
                let gap = c.sub(&cut, &u);
                if gap <= Decimal::ZERO || -gap.adjusted() > p as i64 / 2 {
                    if p == WORK {
                        return self.limit();
                    }
                    p = (2 * p).min(WORK);
                    continue;
                }
                // Near the turning point, |t−1| ≈ sqrt(2(1−e u)).
                // The derivative loses roughly half the digits of the gap.
                let square = c.mul_div(&gap, &Decimal::from(2), &cut);
                distance = Some(c.sqrt(&square));
                digits -= (1 - gap.adjusted()) / 2;
            }
            if self.exact || self.p > PRECISION {
                return self.limit();
            }
            if !lower && u.adjusted() < -(self.p.max(u.precision()) as i64 + 6) {
                // W0(x) is just below x on both sides of zero. The
                // difference is less than 2x² here, smaller than both
                // the input quantum and the destination rounding grid.
                return self.near(x, true);
            }
            if let Some(t) = problem.solve(&mut c, distance, digits)
                && let Some(value) = problem.verify(&mut c, self, &t, digits)
            {
                return value;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }
}
