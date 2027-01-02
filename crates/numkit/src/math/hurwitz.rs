//! Real Hurwitz zeta from a finite sum and an Euler–Maclaurin tail.

use crate::{
    Context, ConversionError, Decimal, Interval, Operand, Rounding, Status, coeff::fits, discrete,
};

/// Cap on directed working precision and initial summands.
const WORK: usize = if Context::MAX_PRECISION < (u32::MAX / 2) as usize {
    Context::MAX_PRECISION
} else {
    (u32::MAX / 2) as usize
};
/// Cap on the number of Bernoulli terms per attempt.
const TERMS: u32 = u32::MAX / 2;
/// Limit on the certified transcendental kernels for fractional orders.
const PLACES: usize = Context::MAX_PRECISION;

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
        let mut base = point(1)?.div_with(x, c)?;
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
        return Ok(product);
    }
    // x^(-s) decreases with x. Its dependence on s reverses at x=1.
    // Directed certified powers retain exact results on decimal grids.
    let (lo, hi) = x.as_bounds();
    let (sl, sh) = s.as_bounds();
    let lower_order = if *hi < Decimal::ONE { sl } else { sh };
    let upper_order = if *lo < Decimal::ONE { sh } else { sl };
    Bounds::new(
        c.with_rounding(Rounding::Floor)
            .pow_certified(hi, &-lower_order),
        c.with_rounding(Rounding::Ceiling)
            .pow_certified(lo, &-upper_order),
    )
}

/// Enclose exp over an interval using monotonicity.
fn exp(c: &Context, exponent: &Bounds) -> Evaluation {
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let (a, b) = exponent.as_bounds();
    Bounds::new(
        down.exp_certified_with_limit(a, PLACES),
        up.exp_certified_with_limit(b, PLACES),
    )
}

/// For s > 1, bound the integral of x^(-s) from t to infinity
/// without projecting t^(-s) into the working exponent range first.
fn positive_integral(
    c: &mut Context,
    t: &Bounds,
    delta: &Bounds,
    integer: Option<u32>,
) -> Evaluation {
    power(c, t, delta, integer.map(|n| n - 1))?.div_with(delta, c)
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
    let shift_exact = Bounds::singleton(shift.clone())?;
    let a = shift_exact.round_with(c)?;
    let extreme = p as i64 + 8;
    if (*order > Decimal::ONE && shift.adjusted() > extreme)
        || (*order >= Decimal::from(2) && shift.adjusted() < -extreme)
    {
        // For extreme shifts the smaller contribution lies beyond the
        // working precision. Integral comparison gives strict bounds.
        let first = power(c, &a, &s, integer)?;
        let integral = positive_integral(c, &a, &delta, integer)?;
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
    let steps = if *shift >= Decimal::from(p) && order <= shift {
        0
    } else {
        p as u32
    };
    if order.adjusted() < -(p as i64) && shift.adjusted() <= c.emax - 20 {
        // ζ(0,a) = 1/2 − a. Keep the variation on the scale of s
        // when the constant terms of the expansion could cancel it.
        let half = Bounds::singleton(Decimal::new(5, 1))?;
        // The first logarithm needs a strictly positive shift, even
        // when its lower bound at working precision would be zero.
        let slope = series(c, &shift_exact, &s, &delta, integer, steps, Form::Slope)?;
        if shift.adjusted() < -extreme {
            // Compare the two small contributions before adding 1/2.
            return slope
                .mul_add_with(&s, &shift_exact.try_neg()?, c)?
                .add_with(&half, c);
        }
        let base = half.sub_with(&shift_exact, c)?;
        return slope.mul_add_with(&s, &base, c);
    }
    if *order < Decimal::ONE && shift.adjusted() < -extreme {
        // Isolate the first term so rounding the finite prefix cannot
        // hide which side of that term the analytic continuation lies on.
        // Use the exact shift for the first power: projecting a tiny
        // positive shift first can produce a zero lower endpoint.
        let tail_shift = a.add_with(&point(1)?, c)?;
        let tail = series(c, &tail_shift, &s, &delta, integer, steps, Form::Ordinary)?;
        return power(c, &shift_exact, &s, integer)?.add_with(&tail, c);
    }
    let value = series(c, &a, &s, &delta, integer, steps, Form::Ordinary)?;
    if *order < Decimal::new(5, 1) && *shift >= Decimal::from(10) {
        // −ln(1−s) < 2s < s ln a, so a^(-s) < 1−s. The integral
        // alone exceeds −a, and the endpoint and remainder are positive.
        let (lo, hi) = value.into_bounds();
        let lower = -shift;
        return Bounds::new(if lo < lower { lower } else { lo }, hi);
    }
    Ok(value)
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
        Form::Ordinary,
    )
}

/// Quantities needed for linear combinations of residue progressions.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Form {
    /// ζ(s,a).
    Ordinary,
    /// ζ(s,a) − 1/(s−1), including the finite part.
    Regular,
    /// (ζ(s,a) − ζ(0,a))/s.
    Slope,
}

/// A directed fractional progression for one residue class.
pub(super) fn fractional(
    c: &mut Context,
    a: &Bounds,
    s: &Bounds,
    delta: &Bounds,
    form: Form,
) -> Evaluation {
    series(c, a, s, delta, None, c.p as u32, form)
}

/// The scale factor q^(−s) for a real order.
pub(super) fn scale(c: &mut Context, q: &Bounds, s: &Bounds) -> Evaluation {
    power(c, q, s, None)
}

/// (x^(−u) − 1)/u with its finite limit. For w = −u ln x let
/// R_k = 1 + w R_(k+1)/(k+2). Then R_0 = (exp(w)−1)/w.
/// For |w| ≤ 1/2 every remaining series has successive absolute
/// ratios at most 1/4. Starting with [0,2] bounds the whole tail.
pub(super) fn difference(c: &mut Context, x: &Bounds, u: &Bounds) -> Evaluation {
    let slope = log(c, x)?.try_neg()?;
    let w = u.mul_with(&slope, c)?;
    let (lo, hi) = w.as_bounds();
    if *lo < Decimal::new(-5, 1) || *hi > Decimal::new(5, 1) {
        // At large shifts near the pole the Taylor seed need not
        // enclose the tail. The direct quotient avoids cancellation
        // in this regime and u is bounded away from zero.
        return exp(c, &w)?.sub_with(&point(1)?, c)?.div_with(u, c);
    }
    // Fewer steps suffice for tiny w. The seed bounds the remainder
    // at every possible stopping index.
    let exponent = lo.adjusted().max(hi.adjusted());
    let steps = (c.p + 6).div_ceil((-1 - exponent).clamp(1, 512) as usize);
    let mut tail = Bounds::new(Decimal::ZERO, Decimal::from(2))?;
    for k in (0..steps as u32).rev() {
        let term = w.mul_with(&tail, c)?.div_with(&point(k + 2)?, c)?;
        tail = point(1)?.add_with(&term, c)?;
    }
    slope.mul_with(&tail, c)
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
    form: Form,
) -> Evaluation {
    let mut sum = point(0)?;
    for k in 0..steps {
        let x = if k == 0 {
            a.clone()
        } else {
            a.add_with(&point(k)?, c)?
        };
        let term = if form == Form::Slope {
            difference(c, &x, s)?
        } else {
            power(c, &x, s, integer)?
        };
        sum = sum.add_with(&term, c)?;
    }
    let t = a.add_with(&point(steps)?, c)?;
    let mut factor = power(c, &t, s, integer)?;
    if form == Form::Ordinary && *delta.as_bounds().0 > Decimal::ZERO {
        let underflows = factor.as_bounds().0.is_zero();
        if underflows || s.as_bounds().0 > t.as_bounds().1 {
            // The tail lies strictly between the integral and that
            // integral plus t^(-s). Use this comparison when the first
            // tail power underflows or the Bernoulli terms could grow.
            let integral = if underflows {
                positive_integral(c, &t, delta, integer)?
            } else {
                factor.mul_with(&t, c)?.div_with(delta, c)?
            };
            return sum
                .add_with(&integral, c)?
                .add_with(&factor.hull(point(0)?), c);
        }
    }
    let (integral, endpoint) = match form {
        Form::Slope => {
            // [t^(1−s)/(s−1) + t]/s = t (1 + D(t,s))/(s−1).
            let d = difference(c, &t, s)?;
            let value = d
                .add_with(&point(1)?, c)?
                .mul_with(&t, c)?
                .div_with(delta, c)?;
            (value, d)
        }
        Form::Regular => (difference(c, &t, delta)?, factor.clone()),
        Form::Ordinary if integer == Some(1) => (log(c, &t)?.try_neg()?, factor.clone()),
        Form::Ordinary => (factor.mul_with(&t, c)?.div_with(delta, c)?, factor.clone()),
    };
    // Bound the truncation relative to the scale before cancellation.
    let mut scale = integral.as_bounds().1.adjusted();
    if steps != 0 {
        scale = scale.max(sum.as_bounds().1.adjusted());
    }
    // A nonzero correction cannot be enclosed more tightly than one
    // unit at the working exponent floor.
    let cutoff = (scale - c.p as i64 + 6).max(c.etiny() + 1);
    sum = sum.add_with(&integral, c)?;
    sum = sum.add_with(&endpoint.div_with(&point(2)?, c)?, c)?;

    // At odd j, factor = t^(-s-j) (s)_j / (j+1)!,
    // additionally divided by s for the slope.
    let u = point(1)?.div_with(&t, c)?;
    for j in 1..2 * TERMS {
        let rising = if form == Form::Slope && j == 1 {
            // Cancel the initial s in every Bernoulli correction.
            point(1)?
        } else {
            s.add_with(&point(j - 1)?, c)?
        };
        factor = factor
            .mul_with(&rising, c)?
            .mul_with(&u, c)?
            .div_with(&point(j + 1)?, c)?;
        if j % 2 == 0 {
            continue;
        }
        let coefficient = Bounds::from_rational(&discrete::bernoulli_even(j + 1)?, c)?;
        let term = factor.mul_with(&coefficient, c)?;
        let (a, b) = term.as_bounds();
        if j == 2 * TERMS - 1
            || factor.as_bounds().0.is_zero()
            || a.adjusted().max(b.adjusted()) < cutoff
        {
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
    /// The series requires finite precision. Unrepresentable work or
    /// unresolved rounding gives NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(c.hurwitz_zeta(&Decimal::from(2), &half).to_string(), "4.934802201");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn hurwitz_zeta(&mut self, s: &impl Operand, a: &impl Operand) -> Decimal {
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
        if self.exact || self.p > WORK || !fits(self.p as u64) {
            return self.limit();
        }
        if *a == Decimal::ONE {
            // At t=1 the first omitted correction is s/12, so
            // -1/2 - 2s < zeta(s,1) < -1/2 for 0 < s < 1/2.
            if s.adjusted() < -(self.p as i64 + 4) {
                return self.near(&Decimal::new(-5, 1), true);
            }
            // The sum from 2 is strictly positive and at most
            // 2^(-s) (1 + 2/(s-1)). Use 2^4 > 10.
            if *s >= Decimal::from(4 * (self.p as u64 + 4)) {
                return self.near(&Decimal::ONE, false);
            }
        }
        let negative = if *s > Decimal::ONE {
            Some(false)
        } else if *a == Decimal::new(5, 1) {
            // ζ(s,1/2) = (2^s−1) ζ(s,1). At t=1 the Euler–Maclaurin
            // bound 1/(s−1) + 1/2 + s/12 is negative for 0 < s < 1.
            Some(true)
        } else {
            None
        };
        self.refine_hurwitz_bounds(negative, |p| bounds(&s, &a, p))
    }

    /// Accept a strict Hurwitz bound or a linear combination with
    /// at least one nonzero weight only after rounding and flags agree.
    pub(super) fn refine_hurwitz(&mut self, evaluate: impl Fn(usize) -> Evaluation) -> Decimal {
        self.refine_hurwitz_bounds(None, evaluate)
    }

    /// Refine the bounds, using the sign when it is known analytically.
    fn refine_hurwitz_bounds(
        &mut self,
        negative: Option<bool>,
        evaluate: impl Fn(usize) -> Evaluation,
    ) -> Decimal {
        if self.exact || self.p > WORK {
            return self.limit();
        }
        let mut p = (self.p + 24).min(WORK);
        loop {
            if !fits(p as u64) {
                return self.limit();
            }
            let Ok(interval) = evaluate(p) else {
                return self.limit();
            };
            let (l, h) = interval.as_bounds();
            if let Some(negative) = negative
                && (if negative { l } else { h }).adjusted() < self.etiny() - 1
            {
                // The magnitude lies below one tenth of the smallest
                // positive value. The sign distinguishes it from zero.
                return self.extreme(negative, false);
            }
            if !interval.contains_zero() {
                // Strict remainder bounds allow one-sided endpoint rounding.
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

#[cfg(test)]
mod tests {
    use super::{Bounds, Context, ConversionError, Decimal, difference};

    #[test]
    fn regular_part_at_large_shifts() -> Result<(), ConversionError> {
        // |u ln x| exceeds the Taylor seed's range once x > exp(10)
        // for u = ±0.05. Use (2²⁰)^(±0.05) = 2 or 1/2.
        let x = Bounds::singleton(Decimal::from(1 << 20))?;
        let target = Context::DEFAULT;
        let mut work = Context { p: 40, ..target };
        for (u, expected) in [(5, -10), (-5, -20)] {
            let order = Bounds::singleton(Decimal::new(u, 2))?;
            let result = difference(&mut work, &x, &order)?;
            assert!(result.contains(Decimal::from(expected)));
            assert_eq!(
                result.try_round_with(&target)?,
                Some(Decimal::from(expected))
            );
        }
        Ok(())
    }
}
