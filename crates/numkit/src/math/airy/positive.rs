//! Positive-axis Ai via the scaled K_{1/3} integral.

use super::{PRECISION, STEPS, WORK, bounds, initial};
use crate::{Context, ConversionError, Decimal, Interval, Operand, Rounding, Status};

/// Positive-axis enclosures, including underflow to zero.
type Bounds = Interval<Decimal>;

/// Exact small integer.
fn point(n: u32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

/// Enclose the alternating correction to 1/(2√π x^(1/4)). Taylor's
/// theorem on (1+t)^(-1/6) inside the positive integral bounds the
/// error by the first omitted term, even past the least term.
fn correction(x: &Decimal, root: &Bounds, c: Context) -> Result<Bounds, ConversionError> {
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let (a, b) = root.as_bounds();
    // Form 1/(x√x) in two steps. The product itself could overflow.
    let lo = down.div(&Decimal::ONE, x);
    let hi = up.div(&Decimal::ONE, x);
    let lo = down.div(&lo, b);
    let hi = up.div(&hi, a);
    let (mut lower, mut upper) = (Decimal::ONE, Decimal::ONE);
    let (mut l, mut h) = (Decimal::ONE, Decimal::ONE);
    for k in 0..STEPS {
        let factor = Decimal::from((6 * k + 1) * (6 * k + 5));
        let divisor = Decimal::from(48 * (k + 1));
        let previous = h;
        let t = up.mul(&previous, &hi);
        h = up.mul_div(&t, &factor, &divisor);
        let stop = h >= previous || h.adjusted() < -(c.p as i64) || k + 1 == STEPS;
        if !stop {
            l = down.mul(&l, &lo);
            l = down.mul_div(&l, &factor, &divisor);
        }
        if k % 2 == 0 {
            lower = down.sub(&lower, &h);
            if !stop {
                upper = up.sub(&upper, &l);
            }
        } else {
            upper = up.add(&upper, &h);
            if !stop {
                lower = down.add(&lower, &l);
            }
        }
        if stop {
            return Bounds::new(lower, upper);
        }
    }
    Err(ConversionError::Range)
}

/// For x > 32 use the scaled expansion directly. The Taylor solution
/// also works near the transition if cancellation leaves enough digits.
fn enclose(x: &Decimal, p: usize, scaled: bool, series: bool) -> Result<Bounds, ConversionError> {
    let mut c = Context {
        p,
        ..Context::DEFAULT
    };
    let u = Bounds::singleton(x.clone())?;
    let root = u.sqrt_with(&mut c)?;
    let result = if series {
        let data = initial(false).ok_or(ConversionError::Range)?;
        let (lo, hi) = bounds(x, false, p, &data).ok_or(ConversionError::Range)?;
        Bounds::new(lo, hi)?
    } else {
        let tau = Bounds::new(
            c.with_rounding(Rounding::Floor).tau(),
            c.with_rounding(Rounding::Ceiling).tau(),
        )?;
        let divisor = point(2)?
            .mul_with(&tau, &mut c)?
            .mul_with(&root, &mut c)?
            .sqrt_with(&mut c)?;
        correction(x, &root, c)?.div_with(&divisor, &mut c)?
    };
    if series != scaled {
        return Ok(result);
    }
    let z = u
        .mul_with(&root, &mut c)?
        .mul_with(&point(2)?, &mut c)?
        .div_with(&point(3)?, &mut c)?;
    let exponent = if scaled { z } else { z.try_neg()? };
    result.mul_with(&exponent.exp_with(&mut c)?, &mut c)
}

impl Context {
    /// Scaled Ai(x), exp(2x√x/3) times [`Self::airy_ai`] for x ≥ 0.
    /// At positive infinity the limit is positive zero. Negative nonzero
    /// inputs signal invalid operation. Finite inputs allow up to 512
    /// requested digits. Exceeded work limits and unresolved rounding
    /// give quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(8)?;
    /// assert_eq!(c.airy_ai_scaled(&Decimal::from(96)).to_string(), "0.090111289");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn airy_ai_scaled(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(nan) = self.nan(&[&x]) {
            return nan;
        }
        if *x < Decimal::ZERO {
            return self.invalid();
        }
        if x.is_zero() || x.is_infinite() {
            return self.airy(&x, false);
        }
        self.positive_ai(&x, true)
    }

    /// Check both the representation and flags. At an underflowed
    /// lower endpoint use strict positivity of Ai on the positive axis.
    fn decide_ai(&mut self, range: Bounds) -> Option<Decimal> {
        let (lo, hi) = range.into_bounds();
        if lo < Decimal::ZERO || hi <= Decimal::ZERO {
            return None;
        }
        let mut scratch = *self;
        scratch.clear_status();
        let a = if lo.is_zero() {
            scratch.extreme(false, false)
        } else {
            scratch.round(&lo)
        };
        let flags = scratch.clear_status();
        let b = scratch.round(&hi);
        if flags.contains(Status::INEXACT)
            && flags == scratch.status()
            && a.total_cmp(&b).is_eq()
            && (a.is_zero() || a < lo || a > hi)
        {
            self.raise(flags);
            return Some(a);
        }
        None
    }

    /// Evaluate positive Ai, scaled or unscaled, within the common budget.
    pub(super) fn positive_ai(&mut self, x: &Decimal, scaled: bool) -> Decimal {
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let series = *x <= Decimal::from(32);
        // For x > 32 the scaled function is below one and ζ > x.
        // Since e³ > 10, this suffices even for the finest subnormal.
        if !scaled && *x >= Decimal::from(3 * (1 - self.etiny())) {
            return self.extreme(false, false);
        }
        let mut p = self.p + 48;
        loop {
            if let Ok(range) = enclose(x, p, scaled, series)
                && let Some(y) = self.decide_ai(range)
            {
                return y;
            }
            if p == WORK {
                break;
            }
            p = (2 * p).min(WORK);
        }
        // The Taylor tail test requires 2x³ ≤ j(j−1) before its last step.
        let j = 3 * STEPS;
        let mut down = Self::DEFAULT.with_rounding(Rounding::Floor);
        let square = down.mul(x, x);
        let cube = down.mul(&square, x);
        if !series
            && cube <= Decimal::from(j * (j - 1) / 2)
            && let Ok(range) = enclose(x, WORK, scaled, true)
            && let Some(y) = self.decide_ai(range)
        {
            return y;
        }
        self.limit()
    }
}
