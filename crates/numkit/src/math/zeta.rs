//! Real Riemann zeta via Euler's transform and the functional equation.

use alloc::vec::Vec;

use super::finer;
use crate::{
    BigUint, Context, ConversionError, Decimal, Interval, Operand, Rational, Rounding, Small,
    Status, discrete,
};

/// Leave room for the guard places of the series and its elementary calls.
const PRECISION: usize = WORK - 64;
/// Limit after retrying inconclusive endpoint rounding.
const WORK: usize = Context::MAX_PRECISION;
/// Bound the auxiliary log and exponential evaluations.
const PLACES: usize = Context::MAX_PRECISION;

/// Finite outward endpoints in the working context.
type Bounds = (Decimal, Decimal);

/// A failed endpoint evaluation cannot be retried at greater precision.
fn finite(lower: Decimal, upper: Decimal) -> Result<Bounds, ConversionError> {
    if lower.is_finite() && upper.is_finite() {
        Ok((lower, upper))
    } else {
        Err(ConversionError::Range)
    }
}

/// Opposite rounding directions, isolated from the destination context.
const fn contexts(p: usize) -> (Context, Context) {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    (
        c.with_rounding(Rounding::Floor),
        c.with_rounding(Rounding::Ceiling),
    )
}

/// Enclose k^(−s) for a prime k, using an exact denominator for integral s.
fn power(k: usize, s: &Decimal, integer: Option<u32>, p: usize) -> Result<Bounds, ConversionError> {
    let (mut down, mut up) = contexts(p);
    if let Some(n) = integer {
        let denominator = Decimal::from(BigUint::from(k).pow(n));
        return finite(
            down.div(&Decimal::ONE, &denominator),
            up.div(&Decimal::ONE, &denominator),
        );
    }
    let base = Decimal::from(k);
    let l = down.ln_certified_with_limit(&base, PLACES);
    let h = up.ln_certified_with_limit(&base, PLACES);
    let a = down.round(s);
    let b = up.round(s);
    let x = -up.mul(&b, &h);
    let y = -down.mul(&a, &l);
    let lower = down.exp_certified_with_limit(&x, PLACES);
    let upper = up.exp_certified_with_limit(&y, PLACES);
    finite(lower, upper)
}

/// N terms of the Euler-transformed alternating series, scaled by 2^N.
/// Combining columns gives the coefficient of (−1)^(k−1) k^(−s) as
/// sum_{i=k}^N binomial(N,i), which can be updated with exact integers.
fn bounds(
    s: &Decimal,
    p: usize,
    extra: usize,
    powers: &mut Vec<Bounds>,
) -> Result<Option<Bounds>, ConversionError> {
    let (mut down, mut up) = contexts(p);
    let integer = u32::try_from(s).ok().filter(|_| s.is_integer());
    let n = 4 * p;
    let mut weight = BigUint::from(1u8) << n;
    let scale = Decimal::from(weight.clone());
    let mut choose = BigUint::from(1u8);
    let mut lo = Decimal::ZERO;
    let mut hi = Decimal::ZERO;
    // Index powers by the base. Only primes need a logarithm.
    powers.push((Decimal::ZERO, Decimal::ZERO));
    for k in 1..=n {
        let (a, b) = if k == 1 {
            (Decimal::ONE, Decimal::ONE)
        } else if let Some(d) = (2..=k.isqrt()).find(|&d| k.is_multiple_of(d)) {
            let (l, h) = powers.get(d).ok_or(ConversionError::Invalid)?;
            let (x, y) = powers.get(k / d).ok_or(ConversionError::Invalid)?;
            finite(down.mul(l, x), up.mul(h, y))?
        } else {
            // Only the denominator loses digits at the pole.
            power(k, s, integer, if k == 2 { p + extra } else { p })?
        };
        weight -= &choose;
        choose *= n + 1 - k;
        choose /= k;
        let coefficient = Decimal::from(weight.clone()).with_sign(k % 2 == 0);
        if k % 2 == 0 {
            lo = down.fma(&coefficient, &b, &lo);
            hi = up.fma(&coefficient, &a, &hi);
        } else {
            lo = down.fma(&coefficient, &a, &lo);
            hi = up.fma(&coefficient, &b, &hi);
        }
        (lo, hi) = finite(lo, hi)?;
        powers.push((a, b));
    }
    // For s>0 the kth forward difference in Euler's transform is
    // the moment of (1−exp(−t))^k under a Gamma(s,1) density. It lies
    // in [0,1], hence the scaled omitted tail lies in [0,1].
    hi = up.add(&hi, &Decimal::ONE);
    let (a, b) = powers.get(2).ok_or(ConversionError::Invalid)?;
    let minus_two = Decimal::from(-2);
    let l = down.fma(&minus_two, b, &Decimal::ONE);
    let h = up.fma(&minus_two, a, &Decimal::ONE);
    let negative = s < &Decimal::ONE;
    let (l, h) = if negative { (-h, -l) } else { (l, h) };
    let (l, h) = finite(l, h)?;
    if l <= Decimal::ZERO || lo <= Decimal::ZERO {
        return Ok(None);
    }
    let l = down.mul(&l, &scale);
    let h = up.mul(&h, &scale);
    finite(
        down.div(&lo, &h).with_sign(negative),
        up.div(&hi, &l).with_sign(negative),
    )
    .map(Some)
}

impl Context {
    /// Real Riemann zeta ζ(s).
    /// The pole at 1 returns positive infinity with [`Status::DIVISION_BY_ZERO`].
    /// Positive infinity gives 1. Negative infinity signals
    /// [`Status::INVALID_OPERATION`].
    ///
    /// The series requires a finite precision. Negative even integers
    /// give zero. Negative odd integers use an exact Bernoulli ratio
    /// when its index and workspace fit. Other negative inputs use
    /// directed bounds from the functional equation. Unsupported
    /// workspaces and unresolved rounding return quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.zeta(&Decimal::from(2)).to_string(), "1.644934067");
    /// assert_eq!(cx.zeta(&Decimal::from(-2)), Decimal::ZERO);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn zeta(&mut self, s: &impl Operand) -> Decimal {
        let s = s.as_decimal();
        if let Some(n) = self.nan(&[&s]) {
            return n;
        }
        if s.is_infinite() {
            return if s.neg {
                self.invalid()
            } else {
                self.round(&Decimal::ONE)
            };
        }
        let half = Decimal::new(-5, 1);
        if s.is_zero() {
            return self.round(&half);
        }
        if s.neg {
            if s.is_even() {
                return self.round(&Decimal::ZERO);
            }
            if s.is_odd()
                && let Ok(m) = u32::try_from(&s.abs())
                && let Some(index) = m.checked_add(1)
                && let Ok(b) = discrete::bernoulli(index)
                && let Ok(factor) = Rational::new(-1, u128::from(index))
            {
                return (b * factor).to_decimal(self);
            }
            return self.reflected_zeta(&s);
        }
        if *s == Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if self.p > PRECISION || !self.refinable() {
            return self.limit();
        }
        self.positive_zeta(&s)
    }

    /// For t = 1−s, ζ(s) = 2 sin(πs/2) Γ(t) ζ(t) / (2π)^t.
    /// Reduce the sine before rounding the input, even arbitrarily close
    /// to a trivial zero. Combine the large factors in the log domain.
    fn reflected_zeta(&mut self, s: &Decimal) -> Decimal {
        if self.exact {
            return self.limit();
        }
        // ζ'(0) = −ln(2π)/2, so the correction is positive and < |s|.
        if s.adjusted() < -(self.p as i64 + 8) {
            return self.near(&Decimal::new(-5, 1), false);
        }
        let mut exact = Self::UNLIMITED;
        let half = exact.mul(s, &Decimal::new(5, 1));
        if !half.is_finite() {
            return self.limit();
        }
        if s.adjusted() >= 18 {
            // Stirling's lower bound for Γ(t)/(2π)^t exceeds 10^(10^19).
            // A nonzero sine cannot cancel this with MAX_PRECISION digits.
            // Its sign alternates with the parity of floor(|s|/2).
            return self.overflow(!half.coeff.discard(-half.exp, false).0.odd());
        }

        // Preserve t−1 exactly for the positive series near its pole.
        let t = exact.sub(&Decimal::ONE, s);
        if !t.is_finite() {
            return self.limit();
        }
        // Extra places protect the absolute error in the large logarithm.
        let mut p = self.p + 32 + s.adjusted().max(0) as usize;
        while p <= PRECISION && crate::coeff::fits(4 * p as u64 + 64) {
            let Ok((log, negative)) = reflected_log(p, &t, &half) else {
                break;
            };
            let (mut down, mut up) = contexts(p);
            let (a, b) = log.as_bounds();
            let lo = down.exp_certified(a);
            if down.status().contains(Status::OVERFLOW) {
                return self.overflow(negative);
            }
            let hi = up.exp_certified(b);
            if lo.is_nan() || hi.is_nan() {
                break;
            }
            if hi.is_finite() && !hi.is_zero() && hi.adjusted() < self.etiny() - 1 {
                return self.extreme(negative, false);
            }
            if hi.is_finite() {
                let (lo, hi) = if negative { (-hi, -lo) } else { (lo, hi) };
                let mut out = *self;
                out.clear_status();
                // Exclude an exact answer before accepting the inexact flags.
                if let Some(rounded) = out.zeta_round(lo.clone(), hi.clone(), false)
                    && (rounded < lo || rounded > hi)
                {
                    self.raise(out.status());
                    return rounded;
                }
            }
            let Some(next) = finer(p) else {
                break;
            };
            p = next;
        }
        self.limit()
    }

    /// Evaluate the positive series, including internal reflection guard digits.
    fn positive_zeta(&mut self, s: &Decimal) -> Decimal {
        debug_assert!(self.p + 28 <= WORK);
        // For s>1, ζ(s)−1 ≤ 2^(−s)(1+2/(s−1)) by integral comparison.
        if *s > Decimal::from(4 * (self.p + 8)) {
            return self.near(&Decimal::ONE, false);
        }
        // For small positive s, η(s) lies between 1/2 and
        // 1/2 + (1−2^(−s))/2. Hence −3s < ζ(s)+1/2 < 0.
        if s.adjusted() < -(self.p as i64 + 8) {
            return self.near(&Decimal::new(-5, 1), true);
        }

        let (mut down, mut up) = contexts(self.p + 12);
        let delta = down.sub(s, &Decimal::ONE);
        if !delta.is_finite() {
            return self.limit();
        }
        let extra = (-delta.adjusted()).max(0);
        if extra > self.p as i64 + 24 {
            // For s>0, ζ(s) = 1/(s−1) + c(s), with 0<c(s)<1
            // by subtracting the integral on each unit interval.
            // Here the correction is below the last place of either
            // directed reciprocal, including at an exact midpoint.
            let upper = up.sub(s, &Decimal::ONE);
            let lo = down.div(&Decimal::ONE, &upper);
            let hi = up.div(&Decimal::ONE, &delta);
            return self
                .zeta_round(lo, hi, true)
                .unwrap_or_else(|| self.limit());
        }

        let extra = extra as usize;
        let mut powers = Vec::new();
        let mut p = self.p + 28;
        loop {
            // Reserve the power table before forming the 2^(4p) weights.
            // A refused workspace cannot be repaired by increasing p.
            powers.clear();
            if p + extra > PLACES
                || !crate::coeff::fits((p + extra) as u64)
                || powers.try_reserve_exact(4 * p + 1).is_err()
            {
                return self.limit();
            }
            let Ok(enclosure) = bounds(s, p, extra, &mut powers) else {
                return self.limit();
            };
            if let Some((lo, hi)) = enclosure
                && let Some(z) = self.zeta_round(lo, hi, false)
            {
                return z;
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }

    /// Return an inexact value only when both endpoints produce the
    /// same destination representation and the same status flags.
    fn zeta_round(&mut self, a: Decimal, b: Decimal, near_pole: bool) -> Option<Decimal> {
        let round = |v: &Decimal| {
            let mut out = *self;
            out.clear_status();
            let z = if near_pole {
                out.near(v, false)
            } else {
                out.round(v)
            };
            (z, out.status())
        };
        let (left, flags) = round(&a);
        let (right, other) = round(&b);
        if flags.contains(Status::INEXACT) && flags == other && left.total_cmp(&right).is_eq() {
            self.raise(flags);
            Some(left)
        } else {
            None
        }
    }
}

/// Enclose the logarithm of the magnitude and determine the sign separately.
fn reflected_log(
    p: usize,
    t: &Decimal,
    half: &Decimal,
) -> Result<(Interval<Decimal>, bool), ConversionError> {
    let (mut down, mut up) = contexts(p);
    let sine = Interval::new(down.sin_pi(half), up.sin_pi(half))?;
    let negative = sine.as_bounds().1.is_sign_negative();
    let magnitude = if negative { sine.reflected() } else { sine };
    let gamma = Interval::new(down.log_gamma(t).0, up.log_gamma(t).0)?;
    let mut work = Context {
        p,
        ..Context::DEFAULT
    };
    let two = Interval::decimal_point(2, 0);
    let tau = Interval::new(down.pi(), up.pi())?.mul_with(&two, &mut work)?;
    let log_tau = tau.ln_with(&mut work)?;
    let log_ratio = gamma.sub_with(
        &Interval::finite_point(t.clone()).mul_with(&log_tau, &mut work)?,
        &mut work,
    )?;
    let factor = magnitude.mul_with(&zeta_factor(t, down, up)?, &mut work)?;
    let log_factor = factor.mul_with(&two, &mut work)?.ln_with(&mut work)?;
    Ok((log_ratio.add_with(&log_factor, &mut work)?, negative))
}

/// Bound ζ(t) with the Euler transform or an ordinary Dirichlet sum.
fn zeta_factor(
    t: &Decimal,
    mut down: Context,
    mut up: Context,
) -> Result<Interval<Decimal>, ConversionError> {
    let p = down.p;
    if *t < Decimal::from(p.div_ceil(2) + 2) {
        return Interval::new(down.positive_zeta(t), up.positive_zeta(t));
    }
    let mut lo = Decimal::ONE;
    let mut hi = Decimal::ONE;
    if *t <= Decimal::from(4 * (p + 8)) {
        for k in 2..=100 {
            let (a, b) = power(k, t, None, p)?;
            lo = down.add(&lo, &a);
            hi = up.add(&hi, &b);
            // The tail is bounded by k/(t−1) times k^(−t).
            if b.adjusted() < -(p as i64 + 3) {
                break;
            }
        }
    }
    // At k=100, t >= ceil(p/2)+2 gives k^(1−t)/(t−1) <= 10^(−p−2).
    // For an early exit, the bound above is less than 100⋅10^(−p−3).
    // If t > 4(p+8), 2^(−t)(1+2/(t−1)) < 2⋅10^(−p−8).
    let tail = Decimal::raw(false, Small(1), -(p as i64 + 1));
    Interval::new(lo, up.add(&hi, &tail))
}
