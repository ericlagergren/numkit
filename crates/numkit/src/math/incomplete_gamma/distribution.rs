//! Gamma and chi-square distributions from direct incomplete gamma tails.

use crate::{Context, ConversionError, Decimal, Interval, Operand, Rounding, Status};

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
            $arg: &impl Operand,
            shape: &impl Operand,
            scale: &impl Operand,
        ) -> Decimal {
            self.gamma_distribution(
                Request::$op,
                &$arg.as_decimal(),
                &shape.as_decimal(),
                &scale.as_decimal(),
            )
        }

        #[doc = concat!($doc, " for a chi-square distribution with positive degrees of freedom.")]
        pub fn $chi(&mut self, $arg: &impl Operand, df: &impl Operand) -> Decimal {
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
/// [`Status::DIVISION_BY_ZERO`]. Scale transformations use outward bounds.
/// Unresolved results signal [`Status::INSUFFICIENT_STORAGE`].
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
        if !self.refinable() {
            return self.limit();
        }
        let inverse = matches!(op, Request::Inv | Request::Isf);
        let probability = matches!(op, Request::Cdf | Request::Sf);
        if inverse && (*a != Decimal::ONE || *scale == Decimal::ONE) {
            let tail = if op == Request::Inv {
                super::Tail::Lower
            } else {
                super::Tail::Upper
            };
            return self.inverse_gamma(a, x, tail, scale);
        }
        if op == Request::Inv
            && x.adjusted() < -(self.p as i64 + 8)
            && let Ok(mut guard) = Self::new(self.p + 1)
        {
            // This is the remaining shape-one case. For tiny t,
            // t < −ln(1−t) < t+2t². At a short exact scaled product the
            // correction cannot reach the next destination rounding cut.
            let lead = guard.mul(x, scale);
            if lead.is_finite() && !lead.is_zero() && !guard.status().contains(Status::INEXACT) {
                return self.near(&lead, false);
            }
        }
        if probability {
            let mut exact = Self::UNLIMITED;
            let z = exact.div(x, scale);
            if z.is_finite() && !z.is_zero() {
                return if op == Request::Cdf {
                    self.gamma_p(a, &z)
                } else {
                    self.gamma_q(a, &z)
                };
            }
        }
        self.refine_positive(probability, |c| {
            let mut down = c.with_rounding(Rounding::Floor);
            let mut up = c.with_rounding(Rounding::Ceiling);
            let point = |v: &Decimal| Interval::singleton(v.clone());
            if inverse {
                let eval = |w: &mut Self| {
                    if op == Request::Inv {
                        w.gamma_p_inv(a, x)
                    } else {
                        w.gamma_q_inv(a, x)
                    }
                };
                return Interval::new(eval(&mut down), eval(&mut up))?.mul_with(&point(scale)?, c);
            }
            let z = point(x)?.div_with(&point(scale)?, c)?;
            let (l, h) = z.as_bounds();
            match op {
                Request::Cdf => Interval::new(down.gamma_p(a, l), up.gamma_p(a, h)),
                Request::Sf => Interval::new(down.gamma_q(a, h), up.gamma_q(a, l)),
                Request::Pdf => {
                    let g = Interval::new(down.log_gamma(a).0, up.log_gamma(a).0)?;
                    point(a)?
                        .sub_with(&point(&Decimal::ONE)?, c)?
                        .mul_with(&z.ln_with(c)?, c)?
                        .sub_with(&z, c)?
                        .sub_with(&g, c)?
                        .sub_with(&point(scale)?.ln_with(c)?, c)?
                        .exp_with(c)
                }
                Request::Inv | Request::Isf => Err(ConversionError::Invalid),
            }
        })
    }
}
