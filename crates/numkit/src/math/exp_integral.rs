//! Real exponential integrals Ei and Eₙ.

use num_integer::Integer;

use super::{certified_exp, certified_log, constants};
use crate::{
    BigInt, BigUint, Context, ConversionError, Decimal, Interval, Operand, Rounding, Status,
    coeff::ten,
};

/// From this point the asymptotic remainder fits one unit of 10^-w.
const fn cutoff(w: usize) -> u64 {
    6 * (w as u64 + 6)
}

/// A strict enclosure of the real principal value Ei(±x), for x > 0.
/// Accumulate in integer units of 10^-w, including γ and ln(x).
fn series(x: &Decimal, negative: bool, w: usize) -> Result<Interval<Decimal>, ConversionError> {
    let gamma = constants::euler(w);
    let (mut lo, mut hi) = certified_log::bounds(x, w, false);
    lo += BigInt::from(gamma.lo);
    hi += BigInt::from(gamma.hi);

    let scale = ten(w);
    let shift = x.exp + w as i64;
    let (a, lost) = if shift < 0 {
        let (q, lost, _) = x.coeff.discard(-shift, false);
        (q.big(), lost)
    } else {
        (x.coeff.scale(shift as usize).big(), false)
    };
    let b = &a + u8::from(lost);
    let (mut left, mut right) = (scale.clone(), scale.clone());
    // For v ≤ max(128, cutoff(w)) the upper recurrence contracts
    // by at least a factor of two before rounding after 2v terms.
    // See docs/math/exp-integrals.md for the remaining halving count.
    let terms = 4 * cutoff(w).max(128) + 4 * w as u64 + 4;
    for n in 1..=terms {
        // First bound x^n/n!, then divide by n for the integral term.
        let divisor = &scale * n;
        left = left * &a / &divisor;
        right = (right * &b).div_ceil(&divisor);
        let upper = BigInt::from((&right + (n - 1)) / n);
        let subtract = negative && n % 2 != 0;
        if right <= BigUint::from(2u8) && &b * 2u8 <= &scale * (n + 1) {
            // The ratio is below 1/2 from this term onward. The
            // alternating tail has the first omitted term's sign.
            if subtract {
                lo -= upper;
            } else if negative {
                hi += upper;
            } else {
                hi += upper * 2u8;
            }
            let endpoint = |n| {
                let mut y = Decimal::from(n);
                y.exp = -(w as i64);
                y
            };
            return Interval::new(endpoint(lo), endpoint(hi));
        }
        let lower = BigInt::from(&left / n);
        if subtract {
            lo -= upper;
            hi -= lower;
        } else {
            lo += lower;
            hi += upper;
        }
    }
    Err(ConversionError::Range)
}

/// Keep exp(±x)'s exponent separate through multiplication and division
/// so that only the final projection into the caller can change range.
/// The extreme-value guards keep the saved exponent below 2e18 in magnitude.
fn unscale(c: &mut Context, mut e: Decimal, sum: &Decimal, x: &Decimal) -> Decimal {
    let shift = e.exp;
    e.exp = 0;
    let mut value = c.mul_div(&e, sum, x);
    value.exp += shift;
    value
}

/// For x ≥ cutoff(w), x exp(−x) Ei(x) differs from the sum of k!/x^k
/// for 0 ≤ k < 2(w+1) by strictly less than 10^-w. Split the integral
/// at x/2 to avoid the pole, as derived in docs/math/exp-integrals.md.
fn positive_tail(x: &Decimal, w: usize) -> Result<Interval<Decimal>, ConversionError> {
    let places = w + 12 + x.adjusted() as usize;
    let (lo, hi) = certified_exp::bounds(x, places).ok_or(ConversionError::Range)?;
    let endpoint = |e: Decimal, rounding: Rounding| {
        let mut c = Context {
            p: w,
            rounding,
            ..Context::DEFAULT
        };
        let mut sum = Decimal::ONE;
        for k in (1..2 * (w as u64 + 1)).rev() {
            let term = c.mul_div(&sum, &Decimal::from(k), x);
            sum = c.add(&Decimal::ONE, &term);
        }
        let error = Decimal::raw(rounding == Rounding::Floor, crate::Small(1), -(w as i64));
        sum = c.add(&sum, &error);
        unscale(&mut c, e, &sum, x)
    };
    Interval::new(
        endpoint(lo, Rounding::Floor),
        endpoint(hi, Rounding::Ceiling),
    )
}

/// Enclose x exp(x) Eₙ(x) by truncating a positive continued fraction.
/// At each paired step, (x + (j+1)t)/(x + (j+1)t + j+n) increases in
/// both x and the tail t. The exact omitted tail lies strictly in (0,1)
/// for every depth and n ≥ 1. See docs/math/exp-integrals.md.
fn decay(x: &Decimal, n: u32, w: usize) -> Result<Interval<Decimal>, ConversionError> {
    let places = w + 12 + x.adjusted() as usize;
    let (lo, hi) = certified_exp::bounds(&-x, places).ok_or(ConversionError::Range)?;
    let endpoint = |e: Decimal, rounding: Rounding, opposite: Rounding| {
        let mut c = Context {
            p: w,
            rounding,
            ..Context::DEFAULT
        };
        let mut other = c.with_rounding(opposite);
        let mut tail = Decimal::ONE;
        if n != 0 {
            let argument = c.round(x);
            if rounding == Rounding::Floor {
                tail = Decimal::ZERO;
            }
            // Any depth gives rigorous brackets. Keep work proportional
            // to the precision even at n = u32::MAX. Both j and j+n fit
            // in u64 since w is bounded by Context::MAX_PRECISION.
            let n = u64::from(n);
            let depth = w as u64 + n.min(w as u64);
            for j in (0..depth).rev() {
                let t = c.fma(&Decimal::from(j + 1), &tail, &argument);
                let divisor = other.add(&t, &Decimal::from(j + n));
                tail = c.div(&t, &divisor);
            }
        }
        unscale(&mut c, e, &tail, x)
    };
    Interval::new(
        endpoint(lo, Rounding::Floor, Rounding::Ceiling),
        endpoint(hi, Rounding::Ceiling, Rounding::Floor),
    )
}

/// Compute E₀ directly, E₁ from Ei and higher orders by recurrence.
/// Keep interval endpoints throughout, since subtraction can lose digits.
fn en(x: &Decimal, n: u32, w: usize) -> Result<Interval<Decimal>, ConversionError> {
    if n == 1 {
        return series(x, true, w)?.try_neg();
    }
    let mut c = Context {
        p: w,
        ..Context::DEFAULT
    };
    let exponent = -x;
    let exponential = |mode| c.with_rounding(mode).exp_certified(&exponent);
    let e = Interval::new(exponential(Rounding::Floor), exponential(Rounding::Ceiling))?;
    let argument = Interval::singleton(x.clone())?.round_with(&mut c)?;
    if n == 0 {
        return e.div_with(&argument, &mut c);
    }
    // Start at most w steps back. For m >= 2, directly integrating
    // 0 < exp(-xt) < exp(-x) for t > 1 gives
    // 0 < E_m(x) < exp(-x)/(m-1). Each step scales the initial
    // uncertainty by x/j. Refinement moves the seed back toward E_1.
    let m = n
        .saturating_sub(u32::try_from(w).unwrap_or(u32::MAX))
        .max(1);
    let mut value = if m == 1 {
        series(x, true, w)?.try_neg()?
    } else {
        let divisor = Interval::singleton(Decimal::from(m - 1))?;
        e.div_with(&divisor, &mut c)?
            .hull(Interval::singleton(Decimal::ZERO)?)
    };
    for j in m..n {
        let product = argument.mul_with(&value, &mut c)?;
        let divisor = Interval::singleton(Decimal::from(j))?;
        value = e.sub_with(&product, &mut c)?.div_with(&divisor, &mut c)?;
    }
    Ok(value)
}

impl Context {
    /// Real exponential integral Ei(x), the Cauchy principal value of
    /// the integral of exp(t)/t from −∞ to x. Returns −∞ at either
    /// zero with [`Status::DIVISION_BY_ZERO`], −0 at −∞ and +∞ at +∞.
    ///
    /// Finite nonzero inputs require finite precision.
    /// Exceeded work limits or unresolved rounding return quiet
    /// NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.ei(&Decimal::ONE).to_string(), "1.895117816");
    /// assert_eq!(c.expint(1, &Decimal::ONE).to_string(), "0.2193839344");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn ei(&mut self, x: &impl Operand) -> Decimal {
        self.exp_integral(&x.as_decimal(), None)
    }

    /// Generalized exponential integral Eₙ(x) = ∫₁^∞ exp(−xt)/tⁿ dt
    /// at nonnegative integer orders. Negative inputs raise
    /// [`Status::INVALID_OPERATION`]. At either zero return 1/(n−1)
    /// for n ≥ 2 and +∞ with [`Status::DIVISION_BY_ZERO`] otherwise.
    /// At +∞ return +0. Positive finite inputs require finite
    /// precision. Work limits and unresolved rounding
    /// give quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    pub fn expint(&mut self, n: u32, x: &impl Operand) -> Decimal {
        self.exp_integral(&x.as_decimal(), Some(n))
    }

    /// Handle special cases, then refine until the representation,
    /// inexactness and all flags agree at both interior limits.
    fn exp_integral(&mut self, x: &Decimal, order: Option<u32>) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if let Some(n) = order {
            if x.neg && !x.is_zero() {
                return self.invalid();
            }
            if x.is_infinite() {
                return self.round(&Decimal::ZERO);
            }
            if x.is_zero() && n > 1 {
                return self.div(&Decimal::ONE, &Decimal::from(n - 1));
            }
        } else if x.is_infinite() {
            return if x.neg {
                self.round(&-Decimal::ZERO)
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(order.is_none());
        }
        let u = x.abs();
        let Some(mut w) = self.places(0) else {
            return self.limit();
        };
        let large = u > Decimal::from(128);
        if large && (order.is_some() || x.neg) {
            // Eₙ(u) ≤ exp(−u)/u < 10^(−u/3), and Ei(−u) = −E₁(u).
            if u >= Decimal::from(3 * (2 - self.etiny())) {
                return self.extreme(x.neg, false);
            }
        } else if large && u >= Decimal::from(4 * (self.emax + 1)) {
            // Ei(x) > exp(x−1)/x > exp(3x/4) > 10^(x/4).
            return self.overflow(false);
        }
        loop {
            let result = match order {
                Some(n) if large => decay(&u, n, w),
                Some(n) => en(&u, n, w),
                None if large && x.neg => decay(&u, 1, w).and_then(Interval::try_neg),
                None if u >= Decimal::from(cutoff(w)) => positive_tail(&u, w),
                None => series(&u, x.neg, w),
            };
            let Ok(bounds) = result else {
                return self.limit();
            };
            if !bounds.contains_zero() {
                let (lo, hi) = bounds.as_bounds();
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let z = scratch.near(v, upper);
                    (z, scratch.status())
                };
                let (a, flags) = round(lo, false);
                let (b, other) = round(hi, true);
                if (a <= *lo || a >= *hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            let Some(next) = super::finer(w) else {
                return self.limit();
            };
            w = next;
        }
    }
}
