//! Real 0F1, 1F1 and 2F1 with one lower parameter.

use crate::{Context, ConversionError, Decimal, Operand, Rational, Rounding, Status};

/// Maximum requested precision for nonterminating series.
const PRECISION: usize = WORK - 64;
/// Maximum precision after cancellation retries.
const WORK: usize = Context::MAX_PRECISION;
/// Number of recurrence steps per attempt.
const STEPS: u32 = u32::MAX;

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
}

impl Series<'_> {
    /// Exact signed numerator and denominator of t_(k+1) / t_k.
    /// The input budgets bound all coefficient lengths and exponent gaps.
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
        let mut term = Rational::ONE;
        let mut sum = Rational::ONE;
        for k in 0..degree {
            let (n, d) = self.ratio(k);
            term = term.checked_mul_div(&n.to_rational()?, &d.to_rational()?)?;
            sum += &term;
        }
        Ok(sum)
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
        for k in 0..STEPS {
            let (n, d) = self.ratio(k);
            negative ^= n.neg ^ d.neg;
            let n = n.with_sign(false);
            let d = d.with_sign(false);
            a = down.mul_div(&a, &n, &d);
            b = up.mul_div(&b, &n, &d);
            if !a.is_finite() || !b.is_finite() {
                return None;
            }
            if k >= 127 && b.adjusted() < -(p as i64) {
                // For j>=128, all shifted parameters are positive and
                // |t_(j+1)/t_j| <= 3/4 on the accepted domain. The
                // remainder has the sign of t_(k+1) even for x<0.
                let tail = up.mul(&b, &Decimal::from(4));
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
            if !lo.is_finite() || !hi.is_finite() {
                return None;
            }
        }
        None
    }

    /// Euler's transformation can give an exact rational even for an
    /// infinite binomial series. This includes (1−x)^(-a) when b = c.
    fn transformed(&self) -> Option<Rational> {
        let [a, b] = self.upper else { return None };
        let mut exact = Context::UNLIMITED;
        let ca = exact.sub(self.c, *a);
        let cb = exact.sub(self.c, *b);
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
        // The base is positive and unequal to one. A rational root requires
        // d below the bit length of the largest component, so |n| <= 48d
        // also bounds the power even for a long decimal exponent.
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
/// Nonterminating series support parameters of magnitude at most 16
/// and the argument ranges below. Terminating
/// polynomials allow parameters and arguments of magnitude up to 64 and
/// use exact rational arithmetic. Nontrivial inputs allow up to 64 digits
/// per operand and a minimum nonzero magnitude of 10⁻⁶⁴. Unsupported
/// ranges and unresolved rounding give NaN with [`Status::INSUFFICIENT_STORAGE`].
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
    /// Confluent hypergeometric limit function ₀F₁(; c; x) for |x| ≤ 16.
    pub fn hyp0f1(&mut self, c: &impl Operand, x: &impl Operand) -> Decimal {
        self.hypergeometric(&[&c.as_decimal(), &x.as_decimal()])
    }

    /// Kummer's confluent hypergeometric function ₁F₁(a; c; x) for |x| ≤ 16
    /// or |x| ≤ 64 for terminating polynomials.
    pub fn hyp1f1(&mut self, a: &impl Operand, c: &impl Operand, x: &impl Operand) -> Decimal {
        self.hypergeometric(&[&a.as_decimal(), &c.as_decimal(), &x.as_decimal()])
    }

    /// Gauss's hypergeometric function ₂F₁(a, b; c; x) for |x| ≤ 1/2
    /// or |x| ≤ 64 for terminating polynomials.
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
        let limit = Decimal::from(if end.is_some() { 64 } else { 16 });
        if args
            .iter()
            .any(|v| v.precision() > 64 || v.adjusted() < -64 || v.abs() > limit)
        {
            return self.limit();
        }
        let series = Series { upper, c, x };
        if let Some(last) = end {
            let Ok(n) = u32::try_from(&last.abs()) else {
                return self.limit();
            };
            return match series.polynomial(n) {
                Ok(value) => value.to_decimal(self),
                Err(_) => self.limit(),
            };
        }
        if upper.len() == 2 && x.abs() > Decimal::new(5, 1) {
            return self.limit();
        }
        if let Some(value) = series.transformed() {
            return value.to_decimal(self);
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut p = self.p + 32;
        loop {
            if !crate::coeff::fits(p as u64) {
                return self.limit();
            }
            let Some((lo, hi)) = series.bounds(p) else {
                return self.limit();
            };
            let mut out = *self;
            out.clear_status();
            let a = out.round(&lo);
            let flags = out.clear_status();
            let b = out.round(&hi);
            if flags.contains(Status::INEXACT) && flags == out.status() && a.total_cmp(&b).is_eq() {
                self.raise(flags);
                return a;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }
}
