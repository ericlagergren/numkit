//! Log-normal, Weibull and Dirichlet distributions at the caller's precision.

use crate::{Context, Decimal, DecimalOperand, Status};

mod dirichlet;

/// The standard normal kernels accept at most 1,024 working digits.
/// Two exponential steps can each amplify error by up to 19 decimal places.
const GUARD: usize = 64;
/// Maximum requested precision for a composed distribution.
const PRECISION: usize = 1024 - GUARD;

/// Which probability or inverse to evaluate.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Request {
    /// Probability density.
    Pdf,
    /// Lower probability.
    Cdf,
    /// Upper probability.
    Sf,
    /// Inverse lower probability.
    Inv,
    /// Inverse upper probability.
    Isf,
}

impl Request {
    /// Whether the input is a probability.
    const fn inverse(self) -> bool {
        matches!(self, Self::Inv | Self::Isf)
    }
}

/// The first parameter is a log location or a positive shape, respectively.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Law {
    /// Natural logarithm has a normal distribution.
    Lognormal,
    /// Positive shape and scale, zero location.
    Weibull,
}

/// Keep the public API concrete while sharing validation and endpoint rules.
macro_rules! distribution {
    ($(#[$doc:meta])* $name:ident($arg:ident, $a:ident, $b:ident), $law:ident, $request:ident) => {
        $(#[$doc])*
        pub fn $name(
            &mut self,
            $arg: &impl DecimalOperand,
            $a: &impl DecimalOperand,
            $b: &impl DecimalOperand,
        ) -> Decimal {
            self.distribution(
                Law::$law, Request::$request, &$arg.as_decimal(), &$a.as_decimal(), &$b.as_decimal(),
            )
        }
    };
}

/// Log-normal and Weibull distributions. All parameters must be finite.
/// Log-normal `mu` and `sigma` are the mean and positive standard deviation
/// of the natural logarithm. Weibull `shape` and `scale` must both be positive.
///
/// Negative arguments have density and CDF zero and survival one. Inverse
/// methods accept probabilities in [0, 1]. The infinite endpoint raises
/// [`Status::DIVISION_BY_ZERO`]. Invalid parameters or probabilities return
/// NaN with [`Status::INVALID_OPERATION`]. Nontrivial evaluations use guard
/// digits and support at most 960 requested digits. Exceeding the budget
/// returns NaN with [`Status::INSUFFICIENT_STORAGE`]. Results are approximate.
///
/// ```
/// use numkit::{Context, Decimal};
/// let mut cx = Context::new(8)?;
/// let one = Decimal::ONE;
/// let zero = Decimal::ZERO;
/// assert_eq!(cx.lognormal_cdf(&one, &zero, &one), Decimal::new(5, 1));
/// let x = Decimal::from(10);
/// let two = Decimal::from(2);
/// assert_eq!(cx.weibull_cdf(&x, &two, &one), one);
/// assert_eq!(cx.weibull_sf(&x, &two, &one).to_string(), "3.7200760E-44");
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
impl Context {
    distribution!(
        /// Log-normal density. Its value at zero is zero.
        lognormal_pdf(x, mu, sigma), Lognormal, Pdf
    );
    distribution!(
        /// Probability that a log-normal variate is at most `x`.
        lognormal_cdf(x, mu, sigma), Lognormal, Cdf
    );
    distribution!(
        /// Probability that a log-normal variate exceeds `x`, using the
        /// standard normal survival function directly.
        lognormal_sf(x, mu, sigma), Lognormal, Sf
    );
    distribution!(
        /// Log-normal quantile. Zero maps to zero and one to positive infinity.
        lognormal_inv(p, mu, sigma), Lognormal, Inv
    );
    distribution!(
        /// Log-normal inverse survival probability, using the reflected
        /// normal quantile to preserve small upper probabilities.
        lognormal_isf(q, mu, sigma), Lognormal, Isf
    );
    distribution!(
        /// Weibull density. At zero this is positive infinity for shape
        /// below one, the reciprocal scale for shape one and zero otherwise.
        weibull_pdf(x, shape, scale), Weibull, Pdf
    );
    distribution!(
        /// Weibull lower probability, using the exponential minus one
        /// to preserve the small lower tail.
        weibull_cdf(x, shape, scale), Weibull, Cdf
    );
    distribution!(
        /// Weibull survival probability exp(−(x/scale)^shape) on positive inputs.
        weibull_sf(x, shape, scale), Weibull, Sf
    );
    distribution!(
        /// Weibull quantile. Zero maps to zero and one to positive infinity.
        weibull_inv(p, shape, scale), Weibull, Inv
    );
    distribution!(
        /// Weibull inverse survival probability. Zero maps to positive
        /// infinity and one to zero.
        weibull_isf(q, shape, scale), Weibull, Isf
    );

    /// Classify arguments before applying the guard digit budget.
    fn distribution(
        &mut self,
        law: Law,
        op: Request,
        x: &Decimal,
        a: &Decimal,
        b: &Decimal,
    ) -> Decimal {
        if let Some(n) = self.nan(&[x, a, b]) {
            return n;
        }
        if !a.is_finite()
            || !b.is_finite()
            || b <= &Decimal::ZERO
            || (law == Law::Weibull && a <= &Decimal::ZERO)
        {
            return self.invalid();
        }
        if op.inverse() {
            if x < &Decimal::ZERO || x > &Decimal::ONE {
                return self.invalid();
            }
            if x.is_zero() || x == &Decimal::ONE {
                if x.is_zero() == (op == Request::Isf) {
                    self.raise(Status::DIVISION_BY_ZERO);
                    return Decimal::INFINITY;
                }
                return self.round(&Decimal::ZERO);
            }
            if law == Law::Lognormal && a.is_zero() && x == &Decimal::new(5, 1) {
                return self.round(&Decimal::ONE);
            }
        } else if x <= &Decimal::ZERO || x.is_infinite() {
            if law == Law::Weibull && x.is_zero() && op == Request::Pdf {
                if a < &Decimal::ONE {
                    self.raise(Status::DIVISION_BY_ZERO);
                    return Decimal::INFINITY;
                }
                if a == &Decimal::ONE {
                    return self.div(&Decimal::ONE, b);
                }
            }
            let one = if x <= &Decimal::ZERO {
                op == Request::Sf
            } else {
                op == Request::Cdf
            };
            return self.finish(if one { Decimal::ONE } else { Decimal::ZERO }, false);
        } else if law == Law::Lognormal && a.is_zero() && x == &Decimal::ONE && op != Request::Pdf {
            return self.round(&Decimal::new(5, 1));
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut w = Self {
            p: self.p + GUARD,
            ..Self::DEFAULT
        };
        match law {
            Law::Lognormal => self.lognormal(&mut w, op, x, a, b),
            Law::Weibull => self.weibull(&mut w, op, x, a, b),
        }
    }

    /// Each interior result is strictly positive. A zero or infinity in
    /// the wide work context still has to follow the destination direction.
    fn distribution_finish(&mut self, y: Decimal) -> Decimal {
        if y.is_nan() {
            self.limit()
        } else if y.is_zero() || y.is_infinite() {
            self.extreme(false, y.is_infinite())
        } else {
            self.approximate(y, false)
        }
    }

    /// Preserve the side of one when the exponential rounds to one
    /// even at working precision.
    fn distribution_exp(&mut self, w: &mut Self, log: &Decimal) -> Decimal {
        if log.is_finite() && !log.is_zero() && log.adjusted() < -(self.p as i64 + 5) {
            return self.near(&Decimal::ONE, log.neg);
        }
        self.distribution_finish(w.exp(log))
    }

    /// Retry a difference known to be nonzero. The callback returns
    /// the exponent before cancellation and the computed residual. Keep
    /// at least 40 guard digits for the subsequent exponentials.
    fn distribution_difference(
        &self,
        w: &mut Self,
        f: impl Fn(&mut Self) -> (i64, Decimal),
    ) -> Option<Decimal> {
        loop {
            let (magnitude, residual) = f(w);
            if residual.is_nan() {
                return None;
            }
            if residual.is_infinite()
                || (!residual.is_zero()
                    && magnitude - residual.adjusted() <= (w.p - self.p - 40) as i64)
            {
                return Some(residual);
            }
            if w.p == 1024 {
                return None;
            }
            w.p = (w.p * 2).min(1024);
        }
    }

    /// Use normal tail kernels on the standardized log. Retry the
    /// subtraction if cancellation would consume the guard digits.
    fn lognormal(
        &mut self,
        w: &mut Self,
        op: Request,
        x: &Decimal,
        mu: &Decimal,
        sigma: &Decimal,
    ) -> Decimal {
        if op.inverse() {
            if x == &Decimal::new(5, 1) {
                return self.distribution_exp(w, mu);
            }
            let Some(log) = self.distribution_difference(w, |c| {
                let mut z = c.normal_inv(x);
                if op == Request::Isf {
                    z = -z;
                }
                (sigma.adjusted() + z.adjusted() + 1, c.fma(sigma, &z, mu))
            }) else {
                return self.limit();
            };
            return self.distribution_exp(w, &log);
        }
        let log = if x == &Decimal::ONE {
            -mu
        } else if let Some(diff) = self.distribution_difference(w, |c| {
            let lx = c.ln(x);
            if !lx.is_finite() || lx.is_zero() {
                return (0, Decimal::NAN);
            }
            (lx.adjusted(), c.sub(&lx, mu))
        }) {
            diff
        } else {
            return self.limit();
        };
        let z = w.div(&log, sigma);
        if z.is_nan() {
            return self.limit();
        }
        if op != Request::Pdf {
            let small = z.neg ^ (op == Request::Sf);
            if z.is_infinite() {
                return if small {
                    self.extreme(false, false)
                } else {
                    self.near(&Decimal::ONE, true)
                };
            }
            if z.is_zero() {
                return self.near(&Decimal::new(5, 1), small);
            }
            return if op == Request::Cdf {
                self.normal_cdf(&z)
            } else {
                self.normal_sf(&z)
            };
        }
        if z.is_infinite() || (!z.is_zero() && z.adjusted() >= 10) {
            return self.extreme(false, false);
        }
        let density = w.normal_pdf(&z);
        if density.is_zero() {
            // Dividing a vanishing density by a tiny x can bring it back
            // into range. Combine the exponents before the final exp.
            let at_zero = w.normal_pdf(&Decimal::ZERO);
            let constant = w.ln(&at_zero);
            let square = w.mul(&z, &z);
            let half = w.mul(&square, &Decimal::new(5, 1));
            let mut log_pdf = w.sub(&constant, &half);
            for v in [x, sigma] {
                let lv = w.ln(v);
                log_pdf = w.sub(&log_pdf, &lv);
            }
            return self.distribution_exp(w, &log_pdf);
        }
        let denominator = w.product(x, sigma);
        self.distribution_finish(w.div(&density, &denominator))
    }

    /// Recover an exact small integer power when the logarithmic estimate
    /// alone cannot tell which side of a rounding boundary contains a tail.
    fn weibull_power(mut w: Self, x: &Decimal, k: &Decimal, scale: &Decimal) -> Option<Decimal> {
        if !k.is_integer() || *k > Decimal::from(64) {
            return None;
        }
        w.clear_status();
        let ratio = w.div(x, scale);
        let t = w.pow(&ratio, k);
        (t.is_finite() && !t.is_zero() && !w.status().contains(Status::INEXACT)).then_some(t)
    }

    /// Evaluate the cumulative hazard and its logarithm. Near x = scale
    /// the relative difference retains digits that x / scale would lose.
    fn weibull(
        &mut self,
        w: &mut Self,
        op: Request,
        x: &Decimal,
        k: &Decimal,
        scale: &Decimal,
    ) -> Decimal {
        if op.inverse() {
            let hazard = |c: &mut Self| {
                if op == Request::Inv && x <= &Decimal::new(5, 1) {
                    -c.ln_1p(&(-x))
                } else {
                    let q = if op == Request::Inv {
                        c.sub(&Decimal::ONE, x)
                    } else {
                        x.clone()
                    };
                    -c.ln(&q)
                }
            };
            // Reflect only the upper half, so a tiny survival probability
            // never requires expanding the whole difference from one.
            let reflected;
            let lower = if op == Request::Inv {
                x
            } else if x > &Decimal::new(5, 1) {
                reflected = { Self::UNLIMITED }.sub(&Decimal::ONE, x);
                &reflected
            } else {
                &Decimal::ONE
            };
            let tiny = lower.adjusted() < -(w.p as i64);
            if k == &Decimal::ONE {
                if tiny {
                    // −ln(1−p) is just above p even when it rounds to p.
                    return self.near(&w.product(scale, lower), false);
                }
                let t = hazard(w);
                return self.distribution_finish(w.mul(scale, &t));
            }
            // When the survival probability is close to 1/e, the hazard
            // is close to one. A tiny shape can amplify the lost places.
            let Some(log) = self.distribution_difference(w, |c| {
                let t = hazard(c);
                (0, c.ln(&t))
            }) else {
                return self.limit();
            };
            let power = w.div(&log, k);
            let base = w.ln(scale);
            let result = w.add(&base, &power);
            // For tiny p, p < -ln(1-p) < p+p². At integer k ≥ 1
            // the relative correction after taking the root is below p.
            // Test the closest short candidate, including midpoints.
            if tiny && k.is_integer() && *k <= Decimal::from(64) {
                let mut short = Self {
                    p: self.p + 1,
                    ..Self::DEFAULT
                };
                let lead = short.round(&w.exp(&result));
                if Self::weibull_power(*w, &lead, k, scale).as_ref() == Some(lower) {
                    return self.near(&lead, false);
                }
            }
            return self.distribution_exp(w, &result);
        }
        let ratio = if (x.adjusted() - scale.adjusted()).abs() <= 1 {
            let delta = w.sub(x, scale);
            let relative = w.div(&delta, scale);
            w.ln_1p(&relative)
        } else {
            let a = w.ln(x);
            let b = w.ln(scale);
            w.sub(&a, &b)
        };
        let log_t = w.mul(k, &ratio);
        let t = if k == &Decimal::ONE {
            w.div(x, scale)
        } else {
            w.exp(&log_t)
        };
        if t.is_nan() {
            return self.limit();
        }
        // Both 1-exp(-t) and t exp(-t) are just below t. Recover
        // the exact leading term before applying the tiny correction.
        if op != Request::Sf
            && t.is_finite()
            && !t.is_zero()
            && t.adjusted() < -(w.p as i64)
            && let Some(lead) = Self::weibull_power(*w, x, k, scale)
        {
            if op == Request::Cdf {
                return self.near(&lead, true);
            }
            if op == Request::Pdf {
                w.clear_status();
                let density = w.mul_div(k, &lead, x);
                if density.is_finite()
                    && !density.is_zero()
                    && !w.status().contains(Status::INEXACT)
                {
                    return self.near(&density, true);
                }
            }
        }
        if op == Request::Cdf {
            if t.is_infinite() || t > Decimal::from(3 * (self.p + 8)) {
                return self.near(&Decimal::ONE, true);
            }
            if !t.is_zero() && t.adjusted() < -(w.p as i64) {
                return self.near(&t, true);
            }
            return self.distribution_finish(-w.exp_m1(&(-t)));
        }
        if op == Request::Sf {
            if t.is_zero() {
                return self.near(&Decimal::ONE, true);
            }
            return self.distribution_exp(w, &(-t));
        }
        if t.is_infinite() {
            return self.extreme(false, false);
        }
        // log f(x) = log(k) - log(x) + log(t) - t avoids forming k/x
        // when a large prefactor would offset a small survival probability.
        let lk = w.ln(k);
        let lx = w.ln(x);
        let prefactor = w.sub(&lk, &lx);
        let log_density = w.add(&prefactor, &log_t);
        let result = w.sub(&log_density, &t);
        self.distribution_exp(w, &result)
    }
}

mod multivariate;
