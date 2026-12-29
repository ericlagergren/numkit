//! Invert a regularized gamma tail in y = ln x.

use super::{BigInt, Context, Decimal, Operand, Status, Tail, Work};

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
        for _ in 0..n.saturating_mul(4) + i64::BITS as usize {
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
    /// Interior values use the verified search of [`Self::gamma_q_inv`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(cx.gamma_p_inv(&Decimal::ONE, &half).to_string(), "0.69314718");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn gamma_p_inv(&mut self, a: &impl Operand, p: &impl Operand) -> Decimal {
        self.inverse_gamma(&a.as_decimal(), &p.as_decimal(), Tail::Lower, &Decimal::ONE)
    }

    /// Solve Q(a,x) = q for x ≥ 0, using the upper probability directly
    /// when q ≤ 1/2. Requires finite a > 0 and 0 ≤ q ≤ 1. At q = 1 return
    /// positive zero. At q = 0 return positive infinity and signal
    /// [`Status::DIVISION_BY_ZERO`].
    ///
    /// Both inverses verify a numerical proposal against directed
    /// forward bounds before rounding. Unrepresentable work gives NaN
    /// and signals [`Status::INSUFFICIENT_STORAGE`].
    pub fn gamma_q_inv(&mut self, a: &impl Operand, q: &impl Operand) -> Decimal {
        self.inverse_gamma(&a.as_decimal(), &q.as_decimal(), Tail::Upper, &Decimal::ONE)
    }

    /// Reflect the original probability before any working-precision
    /// rounding. Only the final value uses the destination exponent range.
    pub(super) fn inverse_gamma(
        &mut self,
        a: &Decimal,
        prob: &Decimal,
        mut tail: Tail,
        scale: &Decimal,
    ) -> Decimal {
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
        if *a == Decimal::ONE && *scale == Decimal::ONE {
            return self.reflected_result(|c| {
                if tail == Tail::Lower {
                    c.ln_1p_certified(&(-prob))
                } else {
                    c.ln_certified(prob)
                }
            });
        }
        if !self.refinable() {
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
        // For a tiny shape, P(a,u) >= exp(-u) u^a / Γ(1+a)
        // and Γ(1+a)<=1 on [0,1]. Verify underflow before converting
        // the shape to a fixed-point proposal workspace.
        if a.adjusted() < -20 && *scale <= Decimal::ONE {
            let u = Decimal::raw(false, crate::Coeff::Small(1), self.etiny() - 2);
            let mut c = Self::DEFAULT.with_rounding(crate::Rounding::Floor);
            let log = c.ln_certified(&u);
            let lower = c.fma(a, &log, &(-&u));
            let deficit = -c.exp_m1_certified(&lower);
            if deficit.is_finite()
                && (if tail == Tail::Lower {
                    deficit < Decimal::new(5, 1)
                } else {
                    deficit < *t
                })
            {
                return self.extreme(false, false);
            }
        }
        let extra = (-a.adjusted()).max(0) as u64;
        if extra > Self::MAX_PRECISION as u64 {
            return self.limit();
        }
        // If L^k/k! = t exactly, L < x < L+2L² for L < 1/4.
        // Prove L is a short grid point before using this open cell.
        if tail == Tail::Lower
            && t.adjusted() < -(self.p as i64 + 8)
            && a.is_integer()
            && *a <= Decimal::from(64)
        {
            let n = self.p + 40;
            if let Some(x) = Work::new(n + 48).invert_gamma(a, t, tail, n) {
                let mut guard = Self {
                    p: self.p + 1,
                    ..Self::DEFAULT
                };
                let lead = guard.round(&x);
                if lead.adjusted() < -(self.p as i64 + 8)
                    && self.gamma_leading_term(a, &lead).as_ref() == Some(t)
                {
                    guard.clear_status();
                    let scaled = guard.mul(&lead, scale);
                    if scaled.is_finite()
                        && !scaled.is_zero()
                        && !guard.status().contains(Status::INEXACT)
                    {
                        return self.near(&scaled, false);
                    }
                }
            }
        }
        self.refine_positive(false, |c| {
            use crate::ConversionError;
            let n = c.p + 16;
            let places = n + 48 + extra as usize;
            if places > Self::MAX_PRECISION {
                return Err(ConversionError::Range);
            }
            let w = Work::new(places);
            let x = w
                .invert_gamma(a, t, tail, n)
                .ok_or(ConversionError::Inexact)?;
            let q = tail == Tail::Upper;
            let bracket = super::super::probability::verify(c, &x, t, q, false, |c, z| {
                super::super::probability::gamma(c, z, a, q)
            })?;
            bracket.mul_with(&crate::Interval::singleton(scale.clone())?, c)
        })
    }
}
