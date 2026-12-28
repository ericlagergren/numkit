//! Guarded shifted logarithms, exponentials and log-sum-exp.
//! Accuracy, limits and independent checks are in docs/math/stable-logs.md.

use crate::{Context, Decimal, DecimalOperand, MAX_EXPONENT, Small, Status, math::Work};

/// Preserve the sign and evaluate only the significant digits when the
/// first nonlinear term lies beyond the working precision.
fn linear(w: &Work, x: &Decimal, ten: bool, logarithm: bool) -> Decimal {
    let mut m = x.clone();
    let e = x.adjusted();
    m.exp -= e;
    let factor = if ten { w.ln10() } else { w.ln2() };
    let t = w.fixed(&m);
    let mut v = if logarithm {
        w.decimal(&w.div(&t, &factor))
    } else {
        w.decimal(&w.mul(&t, &factor))
    };
    v.exp += e;
    v
}

impl Context {
    /// A long coefficient can put the linear term so close to a rounding
    /// boundary that the quadratic term determines even the range flags.
    /// The linear term is x times an irrational factor, so its distance
    /// from a boundary can also fall below the input quantum. Keep the
    /// full function unless the quadratic term lies 32 places further
    /// down, provided that the workspace can accommodate cancellation.
    fn linear_shift(&self, x: &Decimal) -> bool {
        let adj = x.adjusted();
        adj < -(self.p as i64 + 32)
            && (2 * (adj + 1) + 32 <= x.exp
                || -adj > self.math_places().saturating_sub(self.p + 32) as i64)
    }

    /// Guarded base-two logarithm of 1 + x. Preserves signed zero.
    /// At −1 signals division by zero. Smaller inputs are invalid.
    pub fn log2p1(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.shifted_log(&x.as_decimal(), false)
    }

    /// Guarded base-ten logarithm of 1 + x, using the context rounding
    /// mode. Domain and signed zero follow [`Self::log2p1`].
    pub fn log10p1(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.shifted_log(&x.as_decimal(), true)
    }

    /// Form the shift exactly near −1. Avoid aligning arbitrarily distant
    /// exponents where the constant or nonlinear term is negligible.
    fn shifted_log(&mut self, x: &Decimal, ten: bool) -> Decimal {
        if !x.is_finite() || x.is_zero() || *x <= -Decimal::ONE {
            return self.ln_1p(x);
        }
        if self.linear_shift(x) {
            return self.refined(0, &[&Self::mantissa(x)], false, |w| {
                Some(linear(w, x, ten, true))
            });
        }
        if ten && x.adjusted() > self.p as i64 + 4 && x.is_power_of_ten() {
            // log10(10^n + 1) lies immediately above n.
            return if self.exact {
                self.limit()
            } else {
                self.near(&Decimal::from(x.adjusted()), false)
            };
        }
        let y = if x.exp > self.math_places() as i64 {
            if self.exact || self.p + 32 > self.math_places() {
                return self.limit();
            }
            x.clone()
        } else {
            let mut exact = Self::UNLIMITED;
            let y = exact.add(x, &Decimal::ONE);
            if !y.is_finite() {
                return self.limit();
            }
            y
        };
        if !ten {
            return self.log2(&y);
        }
        if y.is_power_of_ten() {
            return self.round(&Decimal::from(y.adjusted()));
        }
        let loss = (-x.adjusted()).max(0) as usize;
        self.refined(loss, &[&y], false, |w| {
            Some(w.decimal(&w.div(&w.ln(&y), &w.ln10())))
        })
    }

    /// Guarded 2^x − 1 with the context rounding mode. Preserves signed zero.
    pub fn exp2m1(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.scaled_exp(&x.as_decimal(), false, true)
    }

    /// Guarded 10^x with the context rounding mode. Integer exponents
    /// use a direct decimal exponent shift.
    pub fn exp10(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.scaled_exp(&x.as_decimal(), true, false)
    }

    /// Guarded 10^x − 1, preserving signed zero and tiny results.
    pub fn exp10m1(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.scaled_exp(&x.as_decimal(), true, true)
    }

    /// Integral exponents admit exact decimal coefficients. Large positive
    /// binary powers with more digits than the destination use the series.
    fn scaled_exp(&mut self, x: &Decimal, ten: bool, shifted: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if x.is_zero() {
            return if shifted {
                self.round(x)
            } else {
                self.round(&Decimal::ONE)
            };
        }
        if x.is_infinite() {
            return if x.neg {
                self.finish(
                    if shifted {
                        -Decimal::ONE
                    } else {
                        Decimal::ZERO
                    },
                    false,
                )
            } else {
                Decimal::INFINITY
            };
        }
        if x.adjusted() > 18 {
            if self.exact {
                return self.limit();
            }
            return if shifted && x.neg {
                self.near(&-Decimal::ONE, false)
            } else {
                self.extreme(false, !x.neg)
            };
        }
        if let Ok(n) = i64::try_from(x) {
            if ten {
                let v = Decimal::raw(
                    false,
                    Small(1),
                    n.clamp(-2 * MAX_EXPONENT, 2 * MAX_EXPONENT),
                );
                if !shifted {
                    return self.finish(v, false);
                }
                if self.exact && n.unsigned_abs() > self.math_places() as u64 {
                    return self.limit();
                }
                return self.sub(&v, &Decimal::ONE);
            }
            if n.unsigned_abs() <= (4 * (self.p + 8)) as u64 {
                if n.unsigned_abs() > self.math_places() as u64 {
                    return self.limit();
                }
                let v = if n < 0 {
                    Decimal::raw(false, Small(5).pow((-n) as usize), n)
                } else {
                    Decimal::raw(false, Small(2).pow(n as usize), 0)
                };
                return self.sub(&v, &Decimal::ONE);
            }
        }
        if self.exact || self.p + 32 > self.math_places() {
            return self.limit();
        }
        let tail = if ten { self.p + 8 } else { 4 * (self.p + 8) };
        if shifted && x.neg && x.abs() > Decimal::from(tail) {
            return self.near(&-Decimal::ONE, false);
        }
        if !shifted && x.adjusted() < -(self.p as i64 + 32) {
            return self.near(&Decimal::ONE, x.neg);
        }
        if self.linear_shift(x) {
            return self.refined(0, &[&Self::mantissa(x)], false, |w| {
                Some(linear(w, x, ten, false))
            });
        }
        let loss = if shifted {
            x.adjusted().unsigned_abs()
        } else {
            x.adjusted().max(0) as u64
        };
        self.refined(loss as usize, &[x], false, |w| {
            let factor = if ten { w.ln10() } else { w.ln2() };
            let v = w.exp(&w.mul(&w.fixed(x), &factor));
            if !shifted || v.adjusted() > w.places as i64 {
                return Some(v);
            }
            let mut work = Self {
                p: w.places,
                ..Self::DEFAULT
            };
            Some(work.sub(&v, &Decimal::ONE))
        })
    }

    /// Guarded natural logarithm of exp(x) + exp(y). Factoring out the
    /// larger exponential keeps the smaller exponential at most one.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let x = Decimal::from(10_000);
    /// assert_eq!(cx.logaddexp(&x, &x).to_string(), "10000.693");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn logaddexp(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        let (x, y) = (x.as_decimal(), y.as_decimal());
        if let Some(nan) = self.nan(&[&x, &y]) {
            return nan;
        }
        let (a, b) = if x >= y { (&*x, &*y) } else { (&*y, &*x) };
        if a.is_infinite() || b.is_infinite() {
            return self.round(a);
        }
        if self.exact {
            return self.limit();
        }
        let mut p = self.p + 48;
        while p <= self.math_places() {
            let mut work = Self {
                p,
                work_limit: self.work_limit,
                ..Self::DEFAULT
            };
            let gap = work.sub(b, a);
            if gap.is_infinite() || (!gap.is_zero() && gap.adjusted() > 18) {
                // exp(−10^19) is below every input and output quantum.
                return if a.is_zero() {
                    self.extreme(false, false)
                } else {
                    self.near(a, false)
                };
            }
            let Some(delta) = work.correction(&gap) else {
                return self.limit();
            };
            // Keep the exponent separate so an arbitrarily small positive
            // correction can still choose a side at a rounding boundary.
            let error = Small(1).scale((delta.precision() + 24).saturating_sub(p));
            if delta.coeff > error {
                let lower = Decimal::raw(false, delta.coeff.sub(&error), delta.exp);
                let upper = Decimal::raw(false, delta.coeff.add(&error), delta.exp);
                let mut trial = *self;
                trial.clear_status();
                let lo = trial.add(a, &lower);
                let flags = trial.clear_status();
                let hi = trial.add(a, &upper);
                if flags.contains(Status::INEXACT)
                    && flags == trial.status()
                    && lo.total_cmp(&hi).is_eq()
                {
                    self.raise(flags);
                    return lo;
                }
            }
            p *= 2;
        }
        self.limit()
    }

    /// Evaluate ln(1 + exp(gap)) with relative guard digits. Below
    /// the working range the correction retains its own decimal exponent.
    fn correction(&mut self, gap: &Decimal) -> Option<Decimal> {
        let mut t = self.exp_certified(gap);
        if self.flags.contains(Status::SUBNORMAL) {
            let w = Work::new(self.p);
            t = w.exp(&w.fixed(gap));
        }
        if !t.is_finite() || t.is_zero() {
            return None;
        }
        let lost = (-t.adjusted()).max(0) as u64;
        if lost > self.p as u64 {
            return Some(t);
        }
        let places = self.p + lost as usize;
        if places > self.math_places() {
            return None;
        }
        let w = Work::new(places);
        Some(w.decimal(&w.ln_mantissa(&(w.one() + w.fixed(&t)))))
    }
}
