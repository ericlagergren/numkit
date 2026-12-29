//! Log-normal, Weibull and Dirichlet distributions at the caller's precision.

use super::probability::{directed_bounds, log_gamma};
use crate::{Context, ConversionError, Decimal, Interval, Operand, Rounding, Status};

mod dirichlet;

/// Directed bounds in the working context.
type Bounds = Interval<Decimal>;
/// A single outward evaluation.
type Pass = Result<Bounds, ConversionError>;

/// Exact input.
fn point(x: &Decimal) -> Pass {
    Bounds::singleton(x.clone())
}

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
            $arg: &impl Operand,
            $a: &impl Operand,
            $b: &impl Operand,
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
/// NaN with [`Status::INVALID_OPERATION`]. Interior results use directed enclosures
/// and refine until both endpoints prove rounding and flags. Unrepresentable
/// intermediate values can signal [`Status::INSUFFICIENT_STORAGE`].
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

    /// Classify arguments before evaluating directed bounds.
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
        if law == Law::Weibull && *a == Decimal::ONE && *b == Decimal::ONE {
            return match op {
                Request::Cdf => self.gamma_p(a, x),
                Request::Pdf | Request::Sf => self.gamma_q(a, x),
                Request::Inv => self.gamma_p_inv(a, x),
                Request::Isf => self.gamma_q_inv(a, x),
            };
        }
        self.refine_positive(matches!(op, Request::Cdf | Request::Sf), |c| match law {
            Law::Lognormal => lognormal(c, op, x, a, b),
            Law::Weibull => weibull(c, op, x, a, b),
        })
    }

    /// For a strictly positive result, optionally known to be below
    /// one, project both ends with fresh flags. Agreement on an inexact
    /// result must also rule out the exact rounded value.
    pub(super) fn refine_positive(
        &mut self,
        probability: bool,
        pass: impl FnMut(&mut Context) -> Pass,
    ) -> Decimal {
        self.project_bounds(true, probability, pass)
    }

    /// Verify a density through its log, retaining the sign for log output.
    fn refine_density(
        &mut self,
        logarithm: bool,
        mut f: impl FnMut(&mut Context) -> Pass,
    ) -> Decimal {
        self.project_bounds(!logarithm, false, |c| {
            let log = f(c)?;
            if logarithm { Ok(log) } else { log.exp_with(c) }
        })
    }

    /// All exact shortcuts precede this adaptive calculation.
    pub(super) fn project_bounds(
        &mut self,
        positive: bool,
        probability: bool,
        pass: impl FnMut(&mut Context) -> Pass,
    ) -> Decimal {
        self.project_with_cut(positive, probability, |_, _| None, pass)
    }

    /// When an enclosure straddles a rounding boundary, its endpoint can
    /// suggest a cut. Only an independent proof may settle it. Failed
    /// attempts leave the caller's status untouched and refinement proceeds.
    pub(super) fn project_with_cut(
        &mut self,
        positive: bool,
        probability: bool,
        mut cut: impl FnMut(&mut Context, &Decimal) -> Option<Decimal>,
        mut pass: impl FnMut(&mut Context) -> Pass,
    ) -> Decimal {
        if !self.refinable() {
            return self.limit();
        }
        let mut p = self.p + 24;
        while let Ok(mut c) = Self::new(p) {
            match pass(&mut c) {
                Ok(bounds) => {
                    if let Some(value) = self.round_enclosure(&c, positive, probability, &bounds) {
                        return value;
                    }
                    let mut probe = *self;
                    probe.clear_status();
                    if let Some(exact) = cut(&mut probe, bounds.as_bounds().0)
                        && !exact.is_nan()
                    {
                        self.raise(probe.status());
                        return exact;
                    }
                }
                Err(ConversionError::Inexact) => {}
                Err(_) => break,
            }
            let Some(next) = super::finer(p) else {
                break;
            };
            p = next;
        }
        self.limit()
    }

    /// Project one enclosure when it proves the rounded value and flags.
    fn round_enclosure(
        &mut self,
        c: &Context,
        positive: bool,
        probability: bool,
        bounds: &Bounds,
    ) -> Option<Decimal> {
        let (lo, hi) = bounds.as_bounds();
        // Internal working precision can pad exact products with
        // zeros. Discard that internal scale before setting flags.
        if bounds.is_singleton() {
            return Some(self.round(&lo.trim()));
        }
        if positive && !hi.is_zero() && hi.adjusted() < self.etiny() - 1 {
            return Some(self.extreme(false, false));
        }
        if probability && lo > &Decimal::new(9, 1) {
            let gap = c.with_rounding(Rounding::Ceiling).sub(&Decimal::ONE, lo);
            if gap.is_finite() && !gap.is_zero() && gap.adjusted() < -(self.p as i64) - 1 {
                return Some(self.near(&Decimal::ONE, true));
            }
        }
        let mut left = *self;
        left.clear_status();
        let mut right = left;
        let y = left.round(lo);
        let z = right.round(hi);
        if y.total_cmp(&z).is_eq()
            && left.status() == right.status()
            && (&y < lo || &y > hi)
            && left.status().contains(Status::INEXACT)
        {
            self.raise(left.status());
            return Some(y);
        }
        None
    }
}

/// Directed circle constant.
fn circle(c: Context) -> Pass {
    Bounds::new(
        c.with_rounding(Rounding::Floor).pi(),
        c.with_rounding(Rounding::Ceiling).pi(),
    )
}

/// Standardize in log space. Both quantiles use the original probability.
fn lognormal(c: &mut Context, op: Request, x: &Decimal, mu: &Decimal, sigma: &Decimal) -> Pass {
    let scale = Bounds::finite_point(sigma.clone());
    let location = Bounds::finite_point(mu.clone());
    if op.inverse() {
        let z = directed_bounds(c, (x, x), Context::normal_inv_certified)?;
        let z = if op == Request::Isf { z.reflected() } else { z };
        let log = z.mul_add_with(&scale, &location, c)?;
        if log.contains_zero() && !log.is_singleton() {
            return Err(ConversionError::Inexact);
        }
        return log.exp_with(c);
    }
    let lx = Bounds::finite_point(x.clone()).ln_with(c)?;
    let z = lx.sub_with(&location, c)?.div_with(&scale, c)?;
    if op == Request::Pdf {
        // ln f = -z²/2 - ln(x) - ln(sigma) - ln(2*pi)/2.
        let two = Bounds::decimal_point(2, 0);
        let pi = circle(*c)?;
        let normalization = pi.mul_with(&two, c)?.ln_with(c)?;
        return z
            .square_with(c)?
            .add_with(&normalization, c)?
            .div_with(&two, c)?
            .reflected()
            .sub_with(&lx, c)?
            .sub_with(&scale.ln_with(c)?, c)?
            .exp_with(c);
    }
    let z = if op == Request::Sf { z.reflected() } else { z };
    directed_bounds(c, z.as_bounds(), Context::normal_cdf_certified)
}

/// Evaluate the hazard and density in log space, preserving the original
/// operands through cancellation. The shifted exponential handles small CDFs.
fn weibull(c: &mut Context, op: Request, x: &Decimal, k: &Decimal, scale: &Decimal) -> Pass {
    let shape = Bounds::finite_point(k.clone());
    let ls = Bounds::finite_point(scale.clone()).ln_with(c)?;
    let arg = Bounds::finite_point(x.clone());
    if op.inverse() {
        let hazard = if op == Request::Inv {
            let neg = -x;
            directed_bounds(c, (&neg, &neg), Context::ln_1p_certified)?
        } else {
            arg.ln_with(c)?
        }
        .reflected();
        let log = hazard.ln_with(c)?.div_with(&shape, c)?.add_with(&ls, c)?;
        if log.contains_zero() && !log.is_singleton() {
            return Err(ConversionError::Inexact);
        }
        return log.exp_with(c);
    }
    let lx = arg.ln_with(c)?;
    let log_t = if x == scale {
        Bounds::decimal_point(0, 0)
    } else {
        lx.sub_with(&ls, c)?.mul_with(&shape, c)?
    };
    let hazard = log_t.exp_with(c)?;
    match op {
        Request::Cdf => {
            let negative = hazard.reflected();
            directed_bounds(c, negative.as_bounds(), Context::exp_m1_certified)
                .map(Bounds::reflected)
        }
        Request::Sf => hazard.reflected().exp_with(c),
        _ => shape
            .ln_with(c)?
            .sub_with(&lx, c)?
            .add_with(&log_t, c)?
            .sub_with(&hazard, c)?
            .exp_with(c),
    }
}

mod multivariate;
