//! Poisson probabilities and integer quantiles for a decimal mean.

use crate::{Context, Decimal, DecimalOperand, Rounding, Status};

/// Upper limit on the number of terms visited in a single sweep.
const TERMS: u32 = 16_384;
/// Maximum decimal precision for the mass recurrence.
const MASS_WORK: usize = 1024;
/// Precision cap for distinguishing a quantile threshold from a jump.
const SEARCH_WORK: usize = 320;

/// Bound positive finite rates and counts before starting a recurrence.
fn supported(rate: &Decimal) -> bool {
    rate.adjusted() >= -4096 && rate <= &Decimal::from(4096)
}

/// One directed bound for a mass and an accumulated probability.
struct Side {
    /// Context isolated from the output status.
    c: Context,
    /// Positive bound on the mean for forward multiplication.
    rate: Decimal,
    /// Current probability mass.
    mass: Decimal,
    /// Running bound on the requested tail.
    sum: Decimal,
}

impl Side {
    /// Initialize from exp(−λ). Tiny-mass evaluations may separate
    /// this factor and apply its negative correction after the sweep.
    fn new(rate: &Decimal, p: usize, mode: Rounding, separate: bool) -> Option<Self> {
        let mut c = Context {
            p,
            ..Context::DEFAULT
        }
        .with_rounding(mode);
        let mass = if separate {
            Decimal::ONE
        } else if rate.adjusted() < -(p as i64 + 8) {
            // 1−λ < exp(−λ) < 1.
            c.sub(&Decimal::ONE, rate)
        } else {
            c.exp_certified_with_limit(&(-rate), 2048)
        };
        if !mass.is_finite() || mass.is_zero() {
            return None;
        }
        Some(Self {
            rate: c.round(rate),
            mass,
            sum: Decimal::ZERO,
            c,
        })
    }

    /// p(k) = p(k−1) λ/k.
    fn forward(&mut self, k: u32) {
        self.mass = self.c.mul_div(&self.mass, &self.rate, &Decimal::from(k));
    }

    /// p(k−1) = p(k) k/λ. Division needs the opposite rate bound.
    fn backward(&mut self, k: u32, opposite: &Decimal) {
        self.mass = self.c.mul_div(&self.mass, &Decimal::from(k), opposite);
    }

    /// Accumulate this mass in the current direction.
    fn include(&mut self) {
        self.sum = self.c.add(&self.sum, &self.mass);
    }
}

/// A count is accepted only when the threshold is separated at both
/// adjacent jumps. A precision retry is distinct from running out of terms.
enum Search {
    /// Smallest count that satisfies the requested inequality.
    Found(u32),
    /// A jump interval overlaps the input probability.
    Ambiguous,
    /// The series or exponential work budget ran out.
    Limit,
}

/// Search the smaller probability directly, including when the input
/// probability has many leading nines.
fn search(rate: &Decimal, prob: &Decimal, upper: bool, p: usize) -> Search {
    let Some(mut lo) = Side::new(rate, p, Rounding::Floor, false) else {
        return Search::Limit;
    };
    let Some(mut hi) = Side::new(rate, p, Rounding::Ceiling, false) else {
        return Search::Limit;
    };
    let complement = prob > &Decimal::new(5, 1);
    let (l, h) = if complement {
        (lo.c.sub(&Decimal::ONE, prob), hi.c.sub(&Decimal::ONE, prob))
    } else {
        (prob.clone(), prob.clone())
    };
    if upper == complement {
        for k in 0..TERMS {
            if k != 0 {
                lo.forward(k);
                hi.forward(k);
            }
            lo.include();
            hi.include();
            if lo.sum >= h {
                return Search::Found(k);
            }
            if hi.sum >= l {
                return Search::Ambiguous;
            }
        }
        return Search::Limit;
    }

    // Find a starting point for the direct survival sum. After k ≥ 2λ,
    // each successive mass is at most half the previous one.
    let twice = hi.c.mul(&hi.rate, &Decimal::from(2));
    for k in 1..=TERMS {
        lo.forward(k);
        hi.forward(k);
        if Decimal::from(k) < twice || (k < TERMS && hi.mass.adjusted() >= l.adjusted() - p as i64)
        {
            continue;
        }
        // Enclose P(X ≥ k), then descend until P(X ≥ j) exceeds q.
        // The previous bound established P(X > j) ≤ q.
        lo.sum = lo.mass.clone();
        hi.sum = hi.c.mul(&hi.mass, &Decimal::from(2));
        if hi.sum > l {
            return Search::Limit;
        }
        for index in (1..=k).rev() {
            lo.backward(index, &hi.rate);
            hi.backward(index, &lo.rate);
            lo.include();
            hi.include();
            if lo.sum > h {
                return Search::Found(index - 1);
            }
            if hi.sum > l {
                return Search::Ambiguous;
            }
        }
        break;
    }
    Search::Limit
}

/// Poisson probabilities use a nonnegative finite mean λ. A zero mean
/// puts all probability at zero. For nontrivial calculations λ must lie
/// in [10⁻⁴⁰⁹⁶, 4096] and counts are limited to 0 through 16,383.
/// Probabilities support up to 512 requested digits. Unresolved results
/// or exhausted budgets return NaN with [`Status::INSUFFICIENT_STORAGE`].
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
    pub fn poisson_pmf(&mut self, k: i64, rate: &impl DecimalOperand) -> Decimal {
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
        if self.exact || self.p > 512 || k >= i64::from(TERMS) || !supported(&rate) {
            return self.limit();
        }
        let mut p = self.p + 24;
        loop {
            let separate = rate.adjusted() < -(p as i64 + 8);
            let evaluate = |mode| {
                let mut side = Side::new(&rate, p, mode, separate)?;
                for j in 1..=k as u32 {
                    side.forward(j);
                }
                let mut out = *self;
                out.clear_status();
                let z = if separate {
                    out.near(&side.mass, true)
                } else {
                    out.round(&side.mass)
                };
                Some((z, out.status()))
            };
            if let Some((a, flags)) = evaluate(Rounding::Floor)
                && let Some((b, other)) = evaluate(Rounding::Ceiling)
                && flags.contains(Status::INEXACT)
                && flags == other
                && a.total_cmp(&b).is_eq()
            {
                self.raise(flags);
                return a;
            }
            if p == MASS_WORK {
                return self.limit();
            }
            p = (2 * p).min(MASS_WORK);
        }
    }

    /// Cumulative probability P(X ≤ k), using [`Self::gamma_q`].
    pub fn poisson_cdf(&mut self, k: i64, rate: &impl DecimalOperand) -> Decimal {
        self.poisson_tail(k, &rate.as_decimal(), false)
    }

    /// Strict survival probability P(X > k), using [`Self::gamma_p`].
    pub fn poisson_sf(&mut self, k: i64, rate: &impl DecimalOperand) -> Decimal {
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
        if k >= i64::from(TERMS) || !supported(rate) {
            return self.limit();
        }
        let shape = Decimal::from(k + 1);
        if upper {
            self.gamma_p(&shape, rate)
        } else {
            self.gamma_q(&shape, rate)
        }
    }

    /// Least nonnegative k with P(X ≤ k) ≥ p. Compare directed mass
    /// sums independently of the caller's probability precision.
    pub fn poisson_inv(&mut self, p: &impl DecimalOperand, rate: &impl DecimalOperand) -> Decimal {
        self.poisson_quantile(&p.as_decimal(), &rate.as_decimal(), false)
    }

    /// Least nonnegative k with P(X > k) ≤ q. Pass a tiny upper probability
    /// directly to preserve its significant digits.
    pub fn poisson_isf(&mut self, q: &impl DecimalOperand, rate: &impl DecimalOperand) -> Decimal {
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
        if !supported(rate) {
            return self.limit();
        }
        let mut p = 40;
        loop {
            match search(rate, prob, upper, p) {
                Search::Found(k) => {
                    let value = Decimal::from(k);
                    let mut out = *self;
                    out.clear_status();
                    let z = out.round(&value);
                    if z != value {
                        return self.limit();
                    }
                    self.raise(out.status());
                    return z;
                }
                Search::Ambiguous if p < SEARCH_WORK => p *= 2,
                _ => return self.limit(),
            }
        }
    }
}
