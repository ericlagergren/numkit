//! Real 0F1, 1F1 and 2F1 with one lower parameter.

use crate::{Context, ConversionError, Decimal, Operand, Rational, Rounding, Status};

/// Preflight dense integer arithmetic before aligning distant exponents.
fn fits(digits: u128) -> bool {
    digits <= Context::MAX_PRECISION as u128 && crate::coeff::fits(digits as u64)
}

/// The nonpositive integer upper parameter closest to zero determines
/// the first term omitted from a terminating polynomial.
fn termination<'a>(upper: &[&'a Decimal]) -> Option<&'a Decimal> {
    upper
        .iter()
        .copied()
        .filter(|v| v.is_integer() && **v <= Decimal::ZERO)
        .max_by(|a, b| a.total_cmp(b))
}

/// The only variable part of the recurrence is the list of upper parameters.
struct Series<'a> {
    /// Zero, one or two upper parameters.
    upper: &'a [&'a Decimal],
    /// Lower parameter, with any pole already checked.
    c: &'a Decimal,
    /// Real argument.
    x: &'a Decimal,
    /// Width on the common decimal grid, including shifts and differences.
    width: u128,
}

impl Series<'_> {
    /// Exact signed numerator and denominator of t_(k+1) / t_k.
    /// Each product uses at most three factors on the common decimal grid.
    fn ratio(&self, k: u32) -> (Decimal, Decimal) {
        let mut exact = Context::UNLIMITED;
        let index = Decimal::from(k);
        let mut top = self.x.clone();
        for a in self.upper {
            let shifted = exact.add(*a, &index);
            top = exact.mul(&top, &shifted);
        }
        let shifted = exact.add(self.c, &index);
        let bottom = exact.mul(&shifted, &Decimal::from(k + 1));
        (top, bottom)
    }

    /// The terminating series never forms the ratio after its last term.
    fn polynomial(&self, degree: u32) -> Result<Rational, ConversionError> {
        // Each ratio uses at most five rational factors, with each
        // component below 10^width. All partial sums use the product
        // of the denominators. Allow digits for degree+1 and space
        // for intermediate cross products.
        let digits = 5 * self.width * u128::from(degree) + 11;
        if !fits(2 * digits) {
            return Err(ConversionError::Range);
        }
        let mut term = Rational::ONE;
        let mut sum = Rational::ONE;
        for k in 0..degree {
            let (n, d) = self.ratio(k);
            term = term.checked_mul_div(&n.to_rational()?, &d.to_rational()?)?;
            sum += &term;
        }
        Ok(sum)
    }

    /// For all i >= j, bound the absolute ratio by N/D where
    /// N = |x| ∏(j + max(a, 0)), D = j (j + min(c, 0)).
    /// After dividing by j² each numerator factor is nonincreasing
    /// (including missing factors 1/j), and the denominator increases.
    /// Require positive shifts so future signs depend only on x.
    fn geometric(&self, j: u32) -> Option<(Decimal, Decimal)> {
        let mut exact = Context::UNLIMITED;
        let index = Decimal::from(j);
        let mut n = self.x.abs();
        for a in self.upper {
            let shift = exact.add(*a, &index);
            if !shift.is_finite() || shift <= Decimal::ZERO {
                return None;
            }
            n = exact.mul(&n, if shift > index { &shift } else { &index });
        }
        let shift = exact.add(self.c, &index);
        if !shift.is_finite() || shift <= Decimal::ZERO {
            return None;
        }
        let d = exact.mul(&index, if shift < index { &shift } else { &index });
        if n.is_finite() && d.is_finite() && n < d {
            let gap = exact.sub(&d, &n);
            return Some((d, gap));
        }
        None
    }

    /// Bound term magnitudes by positive recurrences and add the signed
    /// intervals. Early factors can have either sign.
    fn bounds(&self, p: usize) -> Option<(Decimal, Decimal)> {
        let c = Context {
            p,
            ..Context::DEFAULT
        };
        let mut down = c.with_rounding(Rounding::Floor);
        let mut up = c.with_rounding(Rounding::Ceiling);
        let (mut lo, mut hi) = (Decimal::ONE, Decimal::ONE);
        let (mut a, mut b) = (Decimal::ONE, Decimal::ONE);
        let mut negative = false;
        // Avoid a futile traversal if the index would overflow first.
        let _ = self.geometric(u32::MAX)?;
        for k in 0..u32::MAX {
            let (n, d) = self.ratio(k);
            negative ^= n.neg ^ d.neg;
            let n = n.with_sign(false);
            let d = d.with_sign(false);
            a = down.mul_div(&a, &n, &d);
            b = up.mul_div(&b, &n, &d);
            if !a.is_finite() || !b.is_finite() {
                return None;
            }
            if b.adjusted() < -(p as i64)
                && let Some((d, gap)) = self.geometric(k + 1)
            {
                // Geometric majorant b/(1−N/D). For alternating terms
                // the tail also has the first omitted term's sign.
                let tail = up.mul_div(&b, &d, &gap);
                if !tail.is_finite() {
                    return None;
                }
                if negative {
                    lo = down.sub(&lo, &tail);
                } else {
                    hi = up.add(&hi, &tail);
                }
                return (lo.is_finite() && hi.is_finite()).then_some((lo, hi));
            }
            if negative {
                lo = down.sub(&lo, &b);
                hi = up.sub(&hi, &a);
            } else {
                lo = down.add(&lo, &a);
                hi = up.add(&hi, &b);
            }
        }
        None
    }

    /// Kummer's transformation gives M(a,c,x) = exp(x) M(c-a,c,-x).
    /// A terminating right-hand polynomial can prove an exact zero.
    /// Limit this extra work to one term per working digit.
    fn kummer_zero(&self, work: usize) -> bool {
        let [a] = self.upper else { return false };
        let ca = Context::UNLIMITED.clone().sub(self.c, *a);
        if !ca.is_finite() || !ca.neg || !ca.is_integer() {
            return false;
        }
        let Ok(degree) = u32::try_from(&ca.abs()) else {
            return false;
        };
        if degree == 0 || degree as usize > work {
            return false;
        }
        let transformed = Series {
            upper: &[&ca],
            x: &-self.x,
            ..*self
        };
        transformed.polynomial(degree) == Ok(Rational::ZERO)
    }

    /// Euler's transformation can give an exact rational even for an
    /// infinite binomial series. This includes (1−x)^(-a) when b = c.
    fn transformed(&self) -> Option<Rational> {
        let [a, b] = self.upper else { return None };
        let mut exact = Context::UNLIMITED;
        let ca = exact.sub(self.c, *a);
        let cb = exact.sub(self.c, *b);
        if !ca.is_finite() || !cb.is_finite() {
            return None;
        }
        let upper = [&ca, &cb];
        let last = termination(&upper)?;
        let series = Series {
            upper: &upper,
            ..*self
        };
        let poly = series.polynomial(u32::try_from(&last.abs()).ok()?).ok()?;
        if poly == Rational::ZERO {
            return Some(poly);
        }
        // For a reduced exponent n/d, take the exact d-th root first.
        let exponent = exact.sub(&ca, *b);
        let (n, d) = exponent.to_rational().ok()?.into_parts();
        let base = exact.sub(&Decimal::ONE, self.x);
        let power = base
            .to_rational()
            .ok()?
            .nth_root_exact(u32::try_from(d).ok()?)
            .ok()?
            .checked_powi(i32::try_from(n).ok()?)
            .ok()?;
        Some(power * poly)
    }
}

/// Real hypergeometric series with one lower parameter. A nonpositive
/// integer lower parameter signals [`Status::INVALID_OPERATION`] unless
/// an upper parameter terminates the series before the first undefined
/// term. In that case the finite polynomial takes precedence over
/// parameter cancellation. Infinite operands also signal invalid operation.
///
/// Terminating polynomials use exact rational arithmetic. The recurrence
/// uses a 32-bit index. Unsupported ranges, insufficient storage and
/// unresolved rounding give NaN with [`Status::INSUFFICIENT_STORAGE`].
///
/// ```
/// use numkit::{Context, Decimal};
/// let mut cx = Context::new(10)?;
/// let one = Decimal::ONE;
/// assert_eq!(cx.hyp0f1(&one, &one).to_string(), "2.279585302");
/// assert_eq!(cx.hyp1f1(&one, &one, &one).to_string(), "2.718281828");
/// assert_eq!(cx.hyp2f1(&one, &one, &one, &Decimal::new(5, 1)), Decimal::from(2));
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
impl Context {
    /// Confluent hypergeometric limit function ₀F₁(; c; x).
    pub fn hyp0f1(&mut self, c: &impl Operand, x: &impl Operand) -> Decimal {
        self.hypergeometric(&[&c.as_decimal(), &x.as_decimal()])
    }

    /// Kummer's confluent hypergeometric function ₁F₁(a; c; x).
    pub fn hyp1f1(&mut self, a: &impl Operand, c: &impl Operand, x: &impl Operand) -> Decimal {
        self.hypergeometric(&[&a.as_decimal(), &c.as_decimal(), &x.as_decimal()])
    }

    /// Gauss's hypergeometric function ₂F₁(a, b; c; x) for |x| < 1
    /// or any finite x for terminating polynomials.
    pub fn hyp2f1(
        &mut self,
        a: &impl Operand,
        b: &impl Operand,
        c: &impl Operand,
        x: &impl Operand,
    ) -> Decimal {
        self.hypergeometric(&[
            &a.as_decimal(),
            &b.as_decimal(),
            &c.as_decimal(),
            &x.as_decimal(),
        ])
    }

    /// Resolve poles and exact polynomial cases before applying series limits.
    fn hypergeometric(&mut self, args: &[&Decimal]) -> Decimal {
        if let Some(n) = self.nan(args) {
            return n;
        }
        if args.iter().any(|v| v.is_infinite()) {
            return self.invalid();
        }
        let [upper @ .., c, x] = args else {
            return self.invalid();
        };
        let (c, x) = (*c, *x);
        let end = termination(upper);
        if c.is_integer() && *c <= Decimal::ZERO && end.is_none_or(|a| a < c) {
            return self.invalid();
        }
        if x.is_zero() || end.is_some_and(Decimal::is_zero) {
            return self.round(&Decimal::ONE);
        }
        // Include all u32 indices, the units place and two extra
        // digits for Euler differences and shifts. Three factors
        // cover the largest exact ratio numerator and D − N.
        let mut lo = 0;
        let mut hi = 9;
        for v in args {
            lo = lo.min(v.exp);
            hi = hi.max(v.adjusted());
        }
        let width = (hi - lo + 3) as u128;
        if !fits(3 * width + 1) {
            return self.limit();
        }
        let series = Series { upper, c, x, width };
        if let Some(last) = end {
            let Ok(n) = u32::try_from(&last.abs()) else {
                return self.limit();
            };
            return match series.polynomial(n) {
                Ok(value) => value.to_decimal(self),
                Err(_) => self.limit(),
            };
        }
        if upper.len() == 2 && x.abs() >= Decimal::ONE {
            return self.limit();
        }
        if let Some(value) = series.transformed() {
            return value.to_decimal(self);
        }
        // An exact context has no working precision, so use only
        // the initial guard digits for the optional polynomial.
        let mut p = if self.exact { 32 } else { self.p + 32 };
        if series.kummer_zero(p) {
            return self.round(&Decimal::ZERO);
        }
        if self.exact || !fits(p as u128) {
            return self.limit();
        }
        loop {
            let Some((lo, hi)) = series.bounds(p) else {
                return self.limit();
            };
            let mut out = *self;
            out.clear_status();
            let a = out.round(&lo);
            let flags = out.clear_status();
            let b = out.round(&hi);
            if flags.contains(Status::INEXACT)
                && flags == out.status()
                && a.total_cmp(&b).is_eq()
                && (a < lo || a > hi)
            {
                self.raise(flags);
                return a;
            }
            let Some(next) = super::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
