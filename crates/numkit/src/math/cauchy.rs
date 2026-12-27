//! Cauchy location-scale law, with direct small tails.

use crate::{Context, Decimal, DecimalOperand, Rounding, Small, Status};

/// Symmetry probability.
const HALF: Decimal = Decimal::new(5, 1);
/// The tangent and cotangent formulas agree exactly here.
const QUARTER: Decimal = Decimal::new(25, 2);
/// Bound the precision of a nontrivial evaluation.
const PRECISION: usize = 512;
/// Bound retries after cancellation with a nonzero location.
const WORK: usize = 2048;

/// Choose support and exact endpoint rules.
#[derive(Clone, Copy, PartialEq)]
enum Request {
    /// Probability density.
    Pdf,
    /// Cumulative probability.
    Cdf,
    /// Survival probability.
    Sf,
    /// Lower quantile.
    Inv,
    /// Inverse survival probability.
    Isf,
}

/// Bound the density s/(π(d²+s²)). The arguments fit the full
/// exponent range even before rounding the sum of squares.
fn density(mut c: Context, d: &Decimal, s: &Decimal) -> Decimal {
    let norm = c.mul_add_mul(d, d, s, s);
    let pi_half = c.frac_pi_2();
    let pi = c.mul(&pi_half, &Decimal::from(2));
    let denominator = c.mul(&norm, &pi);
    let mut opposite = c.with_rounding(if c.rounding == Rounding::Floor {
        Rounding::Ceiling
    } else {
        Rounding::Floor
    });
    opposite.div(s, &denominator)
}

/// Work in the nearer quarter turn. The uncertainty allowance around
/// tan_pi guards against intermediate rounding and has no formal proof.
fn displacement(
    p: usize,
    small: &Decimal,
    scale: &Decimal,
    negative: bool,
) -> Option<(Decimal, Decimal)> {
    let mut c = Context {
        p,
        ..Context::DEFAULT
    };
    let reciprocal = small < &QUARTER;
    let mut exact = Context::UNLIMITED;
    let angle = if reciprocal {
        small.clone()
    } else {
        exact.sub(&HALF, small)
    };
    let t = c.tan_pi(&angle);
    if !t.is_finite() || t <= Decimal::ZERO {
        return None;
    }
    let margin = Decimal::raw(false, Small(1), t.adjusted() - p as i64 + 8);
    let mut lo = c.with_rounding(Rounding::Floor);
    let mut hi = c.with_rounding(Rounding::Ceiling);
    let a = lo.sub(&t, &margin);
    let b = hi.add(&t, &margin);
    let (u, v) = if reciprocal {
        (lo.div(scale, &b), hi.div(scale, &a))
    } else {
        (lo.mul(scale, &a), hi.mul(scale, &b))
    };
    Some((u.with_sign(negative), v.with_sign(negative)))
}

/// Share argument order, validation and endpoint handling.
macro_rules! method {
    ($name:ident,$arg:ident,$op:ident,$doc:literal) => {
        #[doc=$doc]
        pub fn $name(
            &mut self,
            $arg: &impl DecimalOperand,
            location: &impl DecimalOperand,
            scale: &impl DecimalOperand,
        ) -> Decimal {
            self.cauchy(
                Request::$op,
                &$arg.as_decimal(),
                &location.as_decimal(),
                &scale.as_decimal(),
            )
        }
    };
}

/// Cauchy distribution with a finite location (the median) and positive
/// finite scale (half the interquartile range). The inverse endpoints
/// return signed infinity with [`Status::DIVISION_BY_ZERO`]. Invalid
/// parameters or probabilities signal [`Status::INVALID_OPERATION`].
///
/// Nontrivial calculations accept 512 output digits and inputs with
/// up to 1,024 coefficient digits and adjusted exponent magnitude up to
/// 16,384. Tails and quantiles use guarded trigonometric estimates.
/// Unsupported precision or unresolved rounding returns a quiet NaN
/// with [`Status::INSUFFICIENT_STORAGE`].
///
/// ```
/// use numkit::{Context, Decimal};
/// let mut cx = Context::new(12)?;
/// let mu = Decimal::from(3);
/// let scale = Decimal::from(2);
/// let q = Decimal::new(25, 2);
/// assert_eq!(cx.cauchy_isf(&q, &mu, &scale), Decimal::from(5));
/// assert_eq!(cx.cauchy_cdf(&Decimal::ONE, &mu, &scale), q);
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
impl Context {
    method!(cauchy_pdf, x, Pdf, "Cauchy probability density at x.");
    method!(
        cauchy_cdf,
        x,
        Cdf,
        "Cauchy cumulative probability P(X ≤ x)."
    );
    method!(
        cauchy_sf,
        x,
        Sf,
        "Direct Cauchy survival probability P(X > x)."
    );
    method!(
        cauchy_inv,
        p,
        Inv,
        "Cauchy quantile for lower probability p."
    );
    method!(
        cauchy_isf,
        q,
        Isf,
        "Cauchy inverse survival function for upper probability q."
    );

    /// Keep the location subtraction and probability complement exact.
    fn cauchy(&mut self, op: Request, x: &Decimal, location: &Decimal, scale: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, location, scale]) {
            return n;
        }
        if !location.is_finite() || !scale.is_finite() || scale <= &Decimal::ZERO {
            return self.invalid();
        }
        let inverse = matches!(op, Request::Inv | Request::Isf);
        if inverse {
            if x < &Decimal::ZERO || x > &Decimal::ONE {
                return self.invalid();
            }
            if x.is_zero() || x == &Decimal::ONE {
                self.raise(Status::DIVISION_BY_ZERO);
                return Decimal::INFINITY.with_sign(x.is_zero() != (op == Request::Isf));
            }
            if x == &HALF {
                return self.round(location);
            }
        } else if x.is_infinite() {
            let one = op != Request::Pdf && x.neg == (op == Request::Sf);
            return self.round(&if one { Decimal::ONE } else { Decimal::ZERO });
        } else if op != Request::Pdf && x == location {
            return self.round(&HALF);
        }
        if [x, location, scale]
            .iter()
            .any(|v| !v.is_zero() && (v.precision() > 1024 || v.adjusted().unsigned_abs() > 16_384))
        {
            return self.limit();
        }
        let mut exact = Self::UNLIMITED;
        let negative = (x < &HALF) != (op == Request::Isf);
        let argument = if inverse {
            let small = if x > &HALF {
                exact.sub(&Decimal::ONE, x)
            } else {
                x.clone()
            };
            if small == QUARTER {
                return if negative {
                    self.sub(location, scale)
                } else {
                    self.add(location, scale)
                };
            }
            small
        } else if x == location {
            Decimal::ZERO
        } else if x.is_zero() {
            -location
        } else if location.is_zero() {
            x.clone()
        } else {
            exact.sub(x, location)
        };
        if matches!(op, Request::Cdf | Request::Sf) {
            if argument.abs() != *scale && (self.exact || self.p > PRECISION) {
                return self.limit();
            }
            // atan2 returns the requested tail directly even when adding
            // a rounded arctangent to 1/2 would lose it.
            let horizontal = if op == Request::Cdf {
                -argument
            } else {
                argument
            };
            return self.atan2_pi(scale, &horizontal);
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut p = self.p + 48;
        loop {
            let (a, b) = if inverse {
                let Some(pair) = displacement(p, &argument, scale, negative) else {
                    return self.limit();
                };
                pair
            } else {
                let c = Self { p, ..Self::DEFAULT };
                (
                    density(c.with_rounding(Rounding::Ceiling), &argument, scale),
                    density(c.with_rounding(Rounding::Floor), &argument, scale),
                )
            };
            let round = |v: &Decimal| {
                let mut out = *self;
                out.clear_status();
                let z = if inverse {
                    out.add(location, v)
                } else {
                    out.round(v)
                };
                (z, out.status())
            };
            let (left, flags) = round(&a);
            let (right, other) = round(&b);
            if flags.contains(Status::INEXACT) && flags == other && left.total_cmp(&right).is_eq() {
                self.raise(flags);
                return left;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }
}
