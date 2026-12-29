//! Poisson probabilities and integer quantiles for a decimal mean.

use crate::{Context, Decimal, Operand, Rounding, Status};

/// Test a quantile jump without ever rounding a probability in the
/// destination format. Each nontrivial CDF is a positive rational
/// multiple of exp(−rate), hence transcendental. Neither it nor its
/// complement can equal the finite decimal threshold.
fn reached(rate: &Decimal, prob: &Decimal, upper: bool, k: i64) -> Option<bool> {
    let mut p = 40;
    loop {
        let c = Context::new(p).ok()?;
        let bound = |mode| c.with_rounding(mode).poisson_tail(k, rate, upper);
        let lo = bound(Rounding::Floor);
        if !lo.is_finite() {
            return None;
        }
        if lo >= *prob {
            return Some(!upper);
        }
        let hi = bound(Rounding::Ceiling);
        if !hi.is_finite() {
            return None;
        }
        if hi <= *prob {
            return Some(upper);
        }
        p = super::super::finer(p)?;
    }
}

/// Exponentially bracket the answer, then bisect. The upper probe
/// saturates at the largest count accepted by the forward methods.
fn search(rate: &Decimal, prob: &Decimal, upper: bool) -> Option<i64> {
    // For λ ≥ 10^20, Markov on 2^(−X) bounds every supported
    // CDF by 2^k exp(−λ/2) < 10^(−10^19), smaller than any positive
    // decimal probability or the complement of any decimal below one.
    if rate.adjusted() >= 20 {
        return None;
    }
    let mut lo = 0i64;
    let mut hi = 0i64;
    while !reached(rate, prob, upper, hi)? {
        lo = hi.checked_add(1)?;
        hi = hi.saturating_mul(2).saturating_add(1);
    }
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if reached(rate, prob, upper, mid)? {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    Some(lo)
}

/// Poisson probabilities use a nonnegative finite mean λ. A zero mean
/// puts all probability at zero. Positive counts use the gamma density
/// and incomplete gamma tails. Quantile searches use the same signed
/// count range as the forward methods. Unrepresentable results return
/// NaN with [`Status::INSUFFICIENT_STORAGE`].
/// Invalid rates and probabilities signal [`Status::INVALID_OPERATION`].
///
/// Quantiles return the exact integer count when representable, raising
/// insufficient storage if the context would change its value. For λ > 0
/// the inverse CDF endpoints are zero and positive infinity. The inverse
/// survival endpoints are reversed. Infinite results raise division by zero.
///
/// ```
/// use numkit::{Context, Decimal};
/// let mut cx = Context::new(8)?;
/// let rate = Decimal::from(2);
/// assert_eq!(cx.poisson_pmf(0, &rate).to_string(), "0.13533528");
/// assert_eq!(cx.poisson_inv(&Decimal::new(9, 1), &rate), Decimal::from(4));
/// assert_eq!(cx.poisson_isf(&Decimal::new(1, 1), &rate), Decimal::from(4));
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
impl Context {
    /// Probability P(X = k). Negative counts have zero probability.
    pub fn poisson_pmf(&mut self, k: i64, rate: &impl Operand) -> Decimal {
        let rate = rate.as_decimal();
        if let Some(n) = self.nan(&[&rate]) {
            return n;
        }
        if !rate.is_finite() || *rate < Decimal::ZERO {
            return self.invalid();
        }
        if k < 0 || rate.is_zero() {
            return self.round(&if k == 0 { Decimal::ONE } else { Decimal::ZERO });
        }
        if k == 0 {
            return self.exp_certified(&(-&*rate));
        }
        if !self.refinable() {
            return self.limit();
        }
        let count = Decimal::from(k);
        // For an exact leading term L = λ^k/k!, L(1−λ) < p_k < L.
        // Compare both ends. The left limit at L alone cannot certify
        // a result when the correction crosses a rounding boundary.
        if rate.adjusted() < -(self.p as i64 + 8)
            && let Some(lead) = if k == 1 {
                Some((*rate).clone())
            } else {
                self.gamma_leading_term(&count, &rate)
            }
            && let Ok(c) = Self::new(self.p + 8)
        {
            let lower = c
                .with_rounding(Rounding::Floor)
                .fma(&(-&*rate), &lead, &lead);
            let mut left = *self;
            left.clear_status();
            let mut right = left;
            let z = left.round(&lower);
            let h = right.near(&lead, true);
            if z.total_cmp(&h).is_eq()
                && left.status() == right.status()
                && left.status().contains(Status::INEXACT)
            {
                self.raise(left.status());
                return z;
            }
        }
        // The unit-scale gamma density at shape k+1 is exactly
        // exp(−λ) λ^k/k!. Form the shape without signed overflow.
        self.gamma_pdf(&*rate, &Decimal::from(k as u64 + 1), &Decimal::ONE)
    }

    /// Cumulative probability P(X ≤ k), using [`Self::gamma_q`].
    pub fn poisson_cdf(&mut self, k: i64, rate: &impl Operand) -> Decimal {
        self.poisson_tail(k, &rate.as_decimal(), false)
    }

    /// Strict survival probability P(X > k), using [`Self::gamma_p`].
    pub fn poisson_sf(&mut self, k: i64, rate: &impl Operand) -> Decimal {
        self.poisson_tail(k, &rate.as_decimal(), true)
    }

    /// Deal with support endpoints before applying the incomplete gamma identity.
    fn poisson_tail(&mut self, k: i64, rate: &Decimal, upper: bool) -> Decimal {
        if let Some(n) = self.nan(&[rate]) {
            return n;
        }
        if !rate.is_finite() || rate < &Decimal::ZERO {
            return self.invalid();
        }
        if k < 0 || rate.is_zero() {
            return self.round(&if (k < 0) == upper {
                Decimal::ONE
            } else {
                Decimal::ZERO
            });
        }
        let shape = Decimal::from(k as u64 + 1);
        if upper {
            self.gamma_p(&shape, rate)
        } else {
            self.gamma_q(&shape, rate)
        }
    }

    /// Least nonnegative k with P(X ≤ k) ≥ p. Compare directed mass
    /// sums independently of the caller's probability precision.
    pub fn poisson_inv(&mut self, p: &impl Operand, rate: &impl Operand) -> Decimal {
        self.poisson_quantile(&p.as_decimal(), &rate.as_decimal(), false)
    }

    /// Least nonnegative k with P(X > k) ≤ q. Pass a tiny upper probability
    /// directly to preserve its significant digits.
    pub fn poisson_isf(&mut self, q: &impl Operand, rate: &impl Operand) -> Decimal {
        self.poisson_quantile(&q.as_decimal(), &rate.as_decimal(), true)
    }

    /// Resolve a jump with progressively tighter directed bounds.
    fn poisson_quantile(&mut self, prob: &Decimal, rate: &Decimal, upper: bool) -> Decimal {
        if let Some(n) = self.nan(&[prob, rate]) {
            return n;
        }
        if !rate.is_finite()
            || rate < &Decimal::ZERO
            || prob < &Decimal::ZERO
            || prob > &Decimal::ONE
        {
            return self.invalid();
        }
        if rate.is_zero() || prob.is_zero() || prob == &Decimal::ONE {
            if !rate.is_zero() && prob.is_zero() == upper {
                self.raise(Status::DIVISION_BY_ZERO);
                return Decimal::INFINITY;
            }
            return self.round(&Decimal::ZERO);
        }
        let Some(k) = search(rate, prob, upper) else {
            return self.limit();
        };
        let value = Decimal::from(k);
        let mut out = *self;
        out.clear_status();
        let z = out.round(&value);
        if z != value {
            return self.limit();
        }
        self.raise(out.status());
        z
    }
}
