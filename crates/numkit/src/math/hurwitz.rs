//! Real Hurwitz zeta from a finite sum and an Euler–Maclaurin tail.

use crate::{
    Context, ConversionError, Decimal, DecimalOperand, Interval, Rounding, Status, discrete,
};

/// Upper limit on requested significant digits.
const PRECISION: usize = 96;
/// Cap on directed working precision and initial summands.
const WORK: usize = 256;
/// Cap on the number of Bernoulli terms per attempt.
const TERMS: u32 = 112;
/// Limit on the certified transcendental kernels for fractional orders.
const PLACES: usize = 1024;

/// All arithmetic on intervals is private to the current attempt.
type Bounds = Interval<Decimal>;
/// Working bounds or a failure to produce finite endpoints.
type Evaluation = Result<Bounds, ConversionError>;

/// Enclose a small nonnegative integer.
fn point(n: u32) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// Directed logs of both endpoints of a positive interval.
fn log(c: &Context, x: &Bounds) -> Evaluation {
    let (a, b) = x.as_bounds();
    Bounds::new(
        c.with_rounding(Rounding::Floor)
            .ln_certified_with_limit(a, PLACES),
        c.with_rounding(Rounding::Ceiling)
            .ln_certified_with_limit(b, PLACES),
    )
}

/// Enclose x^(-s) for x>0. Use repeated squaring at integral orders.
fn power(c: &mut Context, x: &Bounds, s: &Bounds, integer: Option<u32>) -> Evaluation {
    if let Some(mut n) = integer {
        let mut base = x.clone();
        let mut product = point(1)?;
        while n != 0 {
            if n % 2 != 0 {
                product = product.mul_with(&base, c)?;
            }
            n >>= 1;
            if n != 0 {
                base = base.square_with(c)?;
            }
        }
        return point(1)?.div_with(&product, c);
    }
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let exponent = log(c, x)?.mul_with(s, c)?.try_neg()?;
    let (a, b) = exponent.as_bounds();
    Bounds::new(
        down.exp_certified_with_limit(a, PLACES),
        up.exp_certified_with_limit(b, PLACES),
    )
}

/// At t=a+N the leading terms are t^(1-s)/(s-1) and t^(-s)/2.
/// Subtract one from the original order before enclosing it, to
/// preserve a small distance to the pole.
fn bounds(order: &Decimal, shift: &Decimal, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let order_exact = Bounds::singleton(order.clone())?;
    let delta = order_exact.sub_with(&point(1)?, c)?;
    let s = order_exact.round_with(c)?;
    let integer = u32::try_from(order).ok().filter(|_| order.is_integer());
    let a = Bounds::singleton(shift.clone())?.round_with(c)?;
    if *order >= Decimal::from(2) && shift.adjusted().unsigned_abs() > p as u64 + 8 {
        // For extreme shifts the smaller contribution lies beyond the
        // working precision. Integral comparison gives strict bounds.
        let first = power(c, &a, &s, integer)?;
        let integral = first.mul_with(&a, c)?.div_with(&delta, c)?;
        let (_, hi) = first.add_with(&integral, c)?.into_bounds();
        let lo = if shift.adjusted() < 0 {
            first
        } else {
            integral
        }
        .into_bounds()
        .0;
        return Bounds::new(lo, hi);
    }
    let steps = if *shift >= Decimal::from(p) {
        0
    } else {
        p as u32
    };
    series(c, &a, &s, &delta, integer, steps)
}

/// A residue progression for a positive integer order, with shift a
/// in (0, 1]. At order one return the finite part at the common pole.
pub(super) fn progression(c: &mut Context, order: u32, a: &Bounds) -> Evaluation {
    let delta = order.checked_sub(1).ok_or(ConversionError::Range)?;
    series(
        c,
        a,
        &point(order)?,
        &point(delta)?,
        Some(order),
        c.p as u32,
    )
}

/// Sum the first steps powers and bound the tail. At the pole,
/// t^(1−s)/(s−1) = 1/(s−1) − ln t + O(s−1). All remaining
/// contributions have finite limits, including the remainder bound.
fn series(
    c: &mut Context,
    a: &Bounds,
    s: &Bounds,
    delta: &Bounds,
    integer: Option<u32>,
    steps: u32,
) -> Evaluation {
    let mut sum = point(0)?;
    for k in 0..steps {
        let x = a.add_with(&point(k)?, c)?;
        sum = sum.add_with(&power(c, &x, s, integer)?, c)?;
    }
    let t = a.add_with(&point(steps)?, c)?;
    let mut factor = power(c, &t, s, integer)?;
    let integral = if integer == Some(1) {
        log(c, &t)?.try_neg()?
    } else {
        factor.mul_with(&t, c)?.div_with(delta, c)?
    };
    // Bound the truncation relative to the scale before cancellation.
    let mut scale = integral.as_bounds().1.adjusted();
    if steps != 0 {
        scale = scale.max(sum.as_bounds().1.adjusted());
    }
    let cutoff = scale - c.p as i64 + 6;
    sum = sum.add_with(&integral, c)?;
    sum = sum.add_with(&factor.div_with(&point(2)?, c)?, c)?;

    // At odd j, factor = t^(-s-j) (s)_j / (j+1)!.
    let u = point(1)?.div_with(&t, c)?;
    for j in 1..2 * TERMS {
        let rising = s.add_with(&point(j - 1)?, c)?;
        factor = factor
            .mul_with(&rising, c)?
            .mul_with(&u, c)?
            .div_with(&point(j + 1)?, c)?;
        if j % 2 == 0 {
            continue;
        }
        let coefficient = Bounds::from_rational(&discrete::bernoulli(j + 1)?, c)?;
        let term = factor.mul_with(&coefficient, c)?;
        let (a, b) = term.as_bounds();
        if j == 2 * TERMS - 1 || a.adjusted().max(b.adjusted()) < cutoff {
            // The exact remainder lies strictly between zero and
            // this first omitted term, even when the series diverges.
            return sum.add_with(&term.hull(point(0)?), c);
        }
        sum = sum.add_with(&term, c)?;
    }
    Err(ConversionError::Range)
}

impl Context {
    /// Real Hurwitz zeta ζ(s,a), with finite s ≥ 0 and finite a > 0.
    /// For s > 1 this is the sum of (a+k)^(-s) for k ≥ 0. Below
    /// the pole it uses the real analytic continuation. The pole at
    /// s = 1 returns +∞ with [`Status::DIVISION_BY_ZERO`]. At s = 0
    /// the value is 1/2 − a. Other domains signal invalid operation.
    ///
    /// The series supports s ≤ 64, up to 96 requested digits and
    /// input adjusted exponents from −1000 to 1000. An exceeded limit
    /// or unresolved evaluation gives NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(c.hurwitz_zeta(&Decimal::from(2), &half).to_string(), "4.934802201");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn hurwitz_zeta(&mut self, s: &impl DecimalOperand, a: &impl DecimalOperand) -> Decimal {
        let s = s.as_decimal();
        let a = a.as_decimal();
        if let Some(nan) = self.nan(&[&s, &a]) {
            return nan;
        }
        if !s.is_finite() || !a.is_finite() || *s < Decimal::ZERO || *a <= Decimal::ZERO {
            return self.invalid();
        }
        if s.is_zero() {
            return self.sub(&Decimal::new(5, 1), &*a);
        }
        if *s == Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if *s > Decimal::from(64) || s.adjusted() < -1000 || a.adjusted().unsigned_abs() > 1000 {
            return self.limit();
        }
        self.refine_hurwitz(|p| bounds(&s, &a, p))
    }

    /// Accept a strict Hurwitz bound or a linear combination with
    /// at least one nonzero weight only after rounding and flags agree.
    pub(super) fn refine_hurwitz(&mut self, evaluate: impl Fn(usize) -> Evaluation) -> Decimal {
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut p = self.p + 24;
        loop {
            let Ok(interval) = evaluate(p) else {
                return self.limit();
            };
            if !interval.contains_zero() {
                // Strict remainder bounds allow one-sided endpoint rounding.
                let (l, h) = interval.as_bounds();
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let y = scratch.near(v, upper);
                    (y, scratch.status())
                };
                let (x, flags) = round(l, false);
                let (y, other) = round(h, true);
                if (x <= *l || x >= *h)
                    && x.total_cmp(&y).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return x;
                }
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }
}
