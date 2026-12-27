//! Invert a regularized gamma tail in y = ln x.

use super::{BigInt, Context, Decimal, DecimalOperand, Status, Tail, Work};

/// Maximum number of tail evaluations per precision pass.
const ITERATIONS: usize = 96;

impl Work {
    /// Compute ln(1 − z) only when the complementary probability is
    /// well resolved at the working scale.
    fn log_complement(&self, z: &Decimal) -> Option<BigInt> {
        let other = self.decimal(&(self.one() - self.fixed(z)));
        (!other.neg && !other.is_zero()).then(|| self.ln(&other))
    }

    /// Bracket with P ≤ x^a / Γ(a+1) and Q ≤ 2^a exp(−x/2).
    /// The increasing residual is ln(P/p) or ln(q/Q).
    fn invert_gamma(&self, a: &Decimal, t: &Decimal, tail: Tail, n: usize) -> Option<Decimal> {
        let shape = self.fixed(a);
        let log_a = self.ln(a);
        let g = self.gamma_normalizer(a, &shape);
        let target = self.ln(t);
        let (lp, lq) = match tail {
            Tail::Lower => (target.clone(), self.log_complement(t)?),
            Tail::Upper => (self.log_complement(t)?, target.clone()),
        };
        let mut lo = self.div(&(&lp + &g), &shape);
        let mut hi = self.ln(&self.decimal(&((&shape - lq) << 1usize)));
        let mut y = if tail == Tail::Lower || lo < -self.one() {
            lo.clone()
        } else {
            hi.clone()
        };
        // Never expand an exponentially large inverse derivative on
        // the wrong side of the distribution. Bisect there instead.
        let max_log = self.ln10() * self.places;
        for _ in 0..ITERATIONS {
            let x = self.exp(&y);
            let log = self.mul(&shape, &y) - &g;
            let log_density = &log - self.fixed(&x) + &log_a;
            let (z, direct) = self.gamma_tail_at(&shape, &x, log, n)?;
            if z.neg || z.is_zero() || z > Decimal::ONE {
                return None;
            }
            let value = if direct == tail {
                self.ln(&z)
            } else {
                self.log_complement(&z)?
            };
            let residual = match tail {
                Tail::Lower => &value - &target,
                Tail::Upper => &target - &value,
            };
            if residual < BigInt::ZERO {
                lo.clone_from(&y);
            } else {
                hi.clone_from(&y);
            }

            // d ln(tail) / dy = ±x f(x) / tail for the gamma density f.
            let ratio = value - log_density;
            if ratio <= max_log {
                let step = self.mul(&residual, &self.fixed(&self.exp(&ratio)));
                if self.below(&step, n) {
                    return Some(x);
                }
                let next = &y - step;
                if lo < next && next < hi {
                    y = next;
                    continue;
                }
            }
            y = (&lo + &hi) >> 1usize;
        }
        None
    }
}

impl Context {
    /// Solve P(a,x) = p for x ≥ 0. Requires finite a > 0 and 0 ≤ p ≤ 1.
    /// At p = 0 return positive zero. At p = 1 return positive infinity
    /// and signal [`Status::DIVISION_BY_ZERO`].
    ///
    /// Interior values are guarded approximations. See [`Self::gamma_q_inv`]
    /// for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(cx.gamma_p_inv(&Decimal::ONE, &half).to_string(), "0.69314718");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn gamma_p_inv(&mut self, a: &impl DecimalOperand, p: &impl DecimalOperand) -> Decimal {
        self.inverse_gamma(&a.as_decimal(), &p.as_decimal(), Tail::Lower)
    }

    /// Solve Q(a,x) = q for x ≥ 0, using the upper probability directly
    /// when q ≤ 1/2. Requires finite a > 0 and 0 ≤ q ≤ 1. At q = 1 return
    /// positive zero. At q = 0 return positive infinity and signal
    /// [`Status::DIVISION_BY_ZERO`].
    ///
    /// Both inverses use guarded approximations with finite precision up
    /// to 512 digits and shapes from 10⁻⁵¹² to 10⁶. Each of two precision
    /// passes allows 96 steps, subject to the [`Self::gamma_q`] series and
    /// fraction limits. Exhaustion or unresolved rounding returns quiet NaN
    /// and signals [`Status::INSUFFICIENT_STORAGE`].
    pub fn gamma_q_inv(&mut self, a: &impl DecimalOperand, q: &impl DecimalOperand) -> Decimal {
        self.inverse_gamma(&a.as_decimal(), &q.as_decimal(), Tail::Upper)
    }

    /// Reflect the original probability before any working-precision
    /// rounding. Only the final value uses the destination exponent range.
    fn inverse_gamma(&mut self, a: &Decimal, prob: &Decimal, mut tail: Tail) -> Decimal {
        if let Some(q) = self.nan(&[a, prob]) {
            return q;
        }
        if !a.is_finite() || a.neg || a.is_zero() || *prob < Decimal::ZERO || *prob > Decimal::ONE {
            return self.invalid();
        }
        if prob.is_zero() || *prob == Decimal::ONE {
            if prob.is_zero() == (tail == Tail::Lower) {
                return self.round(&Decimal::ZERO);
            }
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if self.exact || self.p > 512 || *a > Decimal::from(1_000_000) || a.adjusted() < -512 {
            return self.limit();
        }
        let reflected;
        let t = if *prob > Decimal::new(5, 1) {
            tail = match tail {
                Tail::Lower => Tail::Upper,
                Tail::Upper => Tail::Lower,
            };
            reflected = { Self::UNLIMITED }.sub(&Decimal::ONE, prob);
            if !reflected.is_finite() || reflected.is_zero() {
                return self.limit();
            }
            &reflected
        } else {
            prob
        };
        // For shape one, p < −ln(1−p) < p+p² when p < 1/2.
        if tail == Tail::Lower
            && *a == Decimal::ONE
            && t.adjusted() < -(self.p as i64 + 8)
            && 2 * (t.adjusted() + 1) <= t.exp
        {
            return self.near(t, false);
        }
        let extra = (-a.adjusted()).max(0) as usize;
        for n in [self.p + 40, 2 * self.p + 80] {
            let w = Work::new(n + 48 + extra);
            let Some(mut x) = w.invert_gamma(a, t, tail, n) else {
                continue;
            };
            let cut = x.precision().saturating_sub(n - 8) as i64;
            x.coeff = x.coeff.discard(cut, false).0;
            x.exp += cut;
            if self.certain(&x) {
                return self.approximate(x, false);
            }
            // If L^k/k! = t exactly for small positive integer k,
            // L < x < L + 2L² when L < 1/4. Check both representable
            // values and midpoints with one extra significant digit.
            if tail == Tail::Lower && x.adjusted() < -(self.p as i64 + 8) {
                let mut guard = Self {
                    p: self.p + 1,
                    ..Self::DEFAULT
                };
                let lead = guard.round(&x);
                if self.gamma_leading_term(a, &lead).as_ref() == Some(t) {
                    return self.near(&lead, false);
                }
            }
        }
        self.limit()
    }
}
