//! Real exponential integrals Ei and Eₙ.

use num_integer::Integer;

use super::{certified_log, constants};
use crate::{
    BigInt, BigUint, Context, ConversionError, Decimal, Interval, Operand, Rounding, Status,
    coeff::ten,
};

/// Upper bound on requested significant digits.
const PRECISION: usize = WORK - 64;
/// Fractional places in the series and significant digits in the recurrence.
const WORK: usize = Context::MAX_PRECISION;
/// Maximum number of Taylor terms per attempt.
const TERMS: u32 = u32::MAX - 1;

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
    for n in 1..=TERMS {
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
    /// Finite nonzero inputs require |x| ≤ 128 and finite precision.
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
    /// At +∞ return +0. The work limits match [`Self::ei`].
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
        if self.exact || self.p > PRECISION || u > Decimal::from(128) {
            return self.limit();
        }
        let mut w = self.p + 32;
        loop {
            let result = match order {
                Some(n) => en(&u, n, w),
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
            if w == WORK {
                return self.limit();
            }
            w = (2 * w).min(WORK);
        }
    }
}
