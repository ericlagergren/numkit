//! Gamma and chi-square distributions from direct incomplete gamma tails.

use crate::{Context, Decimal, DecimalOperand, Status};

/// Allow enough extra precision for argument scaling and for cancellation
/// between the terms of the log density near the mode.
const GUARD: usize = 48;

/// Whether to return a density, direct tail or inverse tail.
#[derive(Clone, Copy, PartialEq)]
enum Request {
    /// Probability density.
    Pdf,
    /// Lower cumulative probability.
    Cdf,
    /// Upper cumulative probability.
    Sf,
    /// Lower-tail quantile.
    Inv,
    /// Upper-tail quantile.
    Isf,
}

/// Chi-square uses shape ν/2 and scale 2. Keep the argument order shared
/// with the other distribution methods and the parameter conversion exact.
macro_rules! methods {
    ($gamma:ident, $chi:ident, $arg:ident, $op:ident, $doc:literal) => {
        #[doc = concat!($doc, " for a gamma distribution with positive shape and scale.")]
        pub fn $gamma(
            &mut self,
            $arg: &impl DecimalOperand,
            shape: &impl DecimalOperand,
            scale: &impl DecimalOperand,
        ) -> Decimal {
            self.gamma_distribution(
                Request::$op,
                &$arg.as_decimal(),
                &shape.as_decimal(),
                &scale.as_decimal(),
            )
        }

        #[doc = concat!($doc, " for a chi-square distribution with positive degrees of freedom.")]
        pub fn $chi(&mut self, $arg: &impl DecimalOperand, df: &impl DecimalOperand) -> Decimal {
            let x = $arg.as_decimal();
            let df = df.as_decimal();
            if let Some(n) = self.nan(&[&x, &df]) {
                return n;
            }
            if !df.is_finite() || *df <= Decimal::ZERO {
                return self.invalid();
            }
            let two = Decimal::from(2);
            let mut work = Context::UNLIMITED;
            let a = work.div(&*df, &two);
            if !a.is_finite() || a.is_zero() {
                return self.limit();
            }
            self.gamma_distribution(Request::$op, &x, &a, &two)
        }
    };
}

/// Gamma and chi-square laws have support on nonnegative values. The gamma
/// parameters are shape and **scale**. A chi-square law with ν degrees of
/// freedom is a gamma law with shape ν/2 and scale 2. Parameters must be
/// positive and finite. The CDF and survival function use opposite gamma
/// tails directly, including in the inverse methods.
///
/// Invalid inputs signal [`Status::INVALID_OPERATION`]. Infinite endpoints
/// of the inverse and infinite densities at zero signal
/// [`Status::DIVISION_BY_ZERO`]. Nontrivial evaluations are guarded
/// approximations limited to 464 output digits and shape at most one
/// million. Unresolved results signal [`Status::INSUFFICIENT_STORAGE`].
///
/// ```
/// use numkit::{Context, Decimal};
/// let mut cx = Context::new(8)?;
/// let x = Decimal::from(200);
/// let df = Decimal::from(2);
/// assert_eq!(cx.chi_square_cdf(&x, &df), Decimal::ONE);
/// assert_eq!(cx.chi_square_sf(&x, &df).to_string(), "3.7200760E-44");
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
impl Context {
    methods!(gamma_pdf, chi_square_pdf, x, Pdf, "Probability density");
    methods!(gamma_cdf, chi_square_cdf, x, Cdf, "Cumulative probability");
    methods!(gamma_sf, chi_square_sf, x, Sf, "Survival probability");
    methods!(gamma_inv, chi_square_inv, p, Inv, "Lower-tail quantile");
    methods!(
        gamma_isf,
        chi_square_isf,
        q,
        Isf,
        "Inverse survival probability"
    );

    /// Deal with the support and endpoints before enforcing kernel budgets.
    fn gamma_distribution(
        &mut self,
        op: Request,
        x: &Decimal,
        a: &Decimal,
        scale: &Decimal,
    ) -> Decimal {
        if let Some(n) = self.nan(&[x, a, scale]) {
            return n;
        }
        if !a.is_finite() || !scale.is_finite() || a <= &Decimal::ZERO || scale <= &Decimal::ZERO {
            return self.invalid();
        }
        if matches!(op, Request::Inv | Request::Isf) {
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
        } else if x <= &Decimal::ZERO || x.is_infinite() {
            if op == Request::Pdf && x.is_zero() {
                if a < &Decimal::ONE {
                    self.raise(Status::DIVISION_BY_ZERO);
                    return Decimal::INFINITY;
                }
                if a == &Decimal::ONE {
                    return self.div(&Decimal::ONE, scale);
                }
            }
            let one = if x <= &Decimal::ZERO {
                op == Request::Sf
            } else {
                op == Request::Cdf
            };
            return self.finish(if one { Decimal::ONE } else { Decimal::ZERO }, false);
        }
        if self.exact || self.p > 512 - GUARD || *a > Decimal::from(1_000_000) {
            return self.limit();
        }
        let mut w = Self {
            p: self.p + GUARD,
            ..Self::DEFAULT
        };
        let value = match op {
            Request::Inv | Request::Isf => {
                // Preserve one-sided corrections that would disappear on
                // rounding to nearest in the work context.
                if *scale == Decimal::ONE {
                    return if op == Request::Inv {
                        self.gamma_p_inv(a, x)
                    } else {
                        self.gamma_q_inv(a, x)
                    };
                }
                let unit = if op == Request::Inv {
                    w.gamma_p_inv(a, x)
                } else {
                    w.gamma_q_inv(a, x)
                };
                // Scaling might bring an extreme quantile back in range.
                // Do not multiply an already saturated intermediate.
                if !unit.is_finite() || unit.is_zero() {
                    return self.limit();
                }
                w.clear_status();
                let result = w.mul(&unit, scale);
                // At small integer shape k, if unit^k/k! is exactly the
                // lower probability, the true quantile lies between unit
                // and unit + 2 unit². Scaling exactly preserves the side.
                if unit.adjusted() < -(w.p as i64 + 8)
                    && !w.status().contains(Status::INEXACT)
                    && result.is_finite()
                    && !result.is_zero()
                    && let Some(lead) = w.gamma_leading_term(a, &unit)
                {
                    let lower = if op == Request::Inv {
                        x.clone()
                    } else {
                        { Self::UNLIMITED }.sub(&Decimal::ONE, x)
                    };
                    if lead == lower {
                        return self.near(&result, false);
                    }
                }
                result
            }
            _ => {
                let z = w.div(x, scale);
                if z.is_zero() || !z.is_finite() {
                    return self.limit();
                }
                // An exact argument requires no intermediate tail rounding.
                let exact = !w.status().contains(Status::INEXACT);
                match op {
                    Request::Cdf if exact => return self.gamma_p(a, &z),
                    Request::Sf if exact => return self.gamma_q(a, &z),
                    Request::Cdf => w.gamma_p(a, &z),
                    Request::Sf => w.gamma_q(a, &z),
                    _ => {
                        // ln density = (a - 1) ln(z) - z - ln Γ(a) - ln(scale).
                        let offset = w.sub(a, &Decimal::ONE);
                        let log = w.ln(&z);
                        let t = w.fma(&offset, &log, &(-&z));
                        let (g, _) = w.log_gamma(a);
                        let t = w.sub(&t, &g);
                        let log_scale = w.ln(scale);
                        let y = w.sub(&t, &log_scale);
                        if !y.is_finite() {
                            return self.limit();
                        }
                        if !y.is_zero() && y.adjusted() < -(self.p as i64 + 5) {
                            return self.near(&Decimal::ONE, y.is_sign_negative());
                        }
                        w.exp(&y)
                    }
                }
            }
        };
        if value.is_nan() {
            self.limit()
        } else if value.is_zero() || value.is_infinite() {
            self.extreme(false, value.is_infinite())
        } else if matches!(op, Request::Cdf | Request::Sf) && value == Decimal::ONE {
            self.near(&Decimal::ONE, true)
        } else {
            self.approximate(value, false)
        }
    }
}
