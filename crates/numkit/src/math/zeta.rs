//! Real Riemann zeta via Euler's transform of the Dirichlet eta series.

use alloc::vec::Vec;

use crate::{BigUint, Context, Decimal, Operand, Rational, Rounding, Status, discrete};

/// Limit for the positive real series.
const PRECISION: usize = WORK - 64;
/// Limit after retrying inconclusive endpoint rounding.
const WORK: usize = Context::MAX_PRECISION;
/// Bound the auxiliary log and exponential evaluations.
const PLACES: usize = Context::MAX_PRECISION;
/// Largest magnitude supported by the exact negative odd integer path.
const NEGATIVE_ODD: u32 = 1023;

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
fn power(k: usize, s: &Decimal, integer: Option<u32>, p: usize) -> Option<(Decimal, Decimal)> {
    let (mut down, mut up) = contexts(p);
    if let Some(n) = integer {
        let denominator = Decimal::from(BigUint::from(k).pow(n));
        return Some((
            down.div(&Decimal::ONE, &denominator),
            up.div(&Decimal::ONE, &denominator),
        ));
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
    (lower.is_finite() && upper.is_finite()).then_some((lower, upper))
}

/// N terms of the Euler-transformed alternating series, scaled by 2^N.
/// Combining columns gives the coefficient of (−1)^(k−1) k^(−s) as
/// sum_{i=k}^N binomial(N,i), which can be updated with exact integers.
fn bounds(s: &Decimal, p: usize, extra: usize) -> Option<(Decimal, Decimal)> {
    let (mut down, mut up) = contexts(p);
    let integer = u32::try_from(s).ok().filter(|_| s.is_integer());
    let n = 4 * p;
    let mut weight = BigUint::from(1u8) << n;
    let scale = Decimal::from(weight.clone());
    let mut choose = BigUint::from(1u8);
    let mut lo = Decimal::ZERO;
    let mut hi = Decimal::ZERO;
    let mut powers: Vec<(Decimal, Decimal)> = Vec::with_capacity(n + 1);
    // Index powers by the base. Only primes need a logarithm.
    powers.push((Decimal::ZERO, Decimal::ZERO));
    for k in 1..=n {
        let (a, b) = if k == 1 {
            (Decimal::ONE, Decimal::ONE)
        } else if let Some(d) = (2..=k.isqrt()).find(|&d| k.is_multiple_of(d)) {
            let (l, h) = powers.get(d)?;
            let (x, y) = powers.get(k / d)?;
            (down.mul(l, x), up.mul(h, y))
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
        powers.push((a, b));
    }
    // For s>0 the kth forward difference in Euler's transform is
    // the moment of (1−exp(−t))^k under a Gamma(s,1) density. It lies
    // in [0,1], hence the scaled omitted tail lies in [0,1].
    hi = up.add(&hi, &Decimal::ONE);
    let (a, b) = powers.get(2)?;
    let minus_two = Decimal::from(-2);
    let l = down.fma(&minus_two, b, &Decimal::ONE);
    let h = up.fma(&minus_two, a, &Decimal::ONE);
    let negative = s < &Decimal::ONE;
    let (l, h) = if negative { (-h, -l) } else { (l, h) };
    if l <= Decimal::ZERO || lo <= Decimal::ZERO {
        return None;
    }
    let l = down.mul(&l, &scale);
    let h = up.mul(&h, &scale);
    Some((
        down.div(&lo, &h).with_sign(negative),
        up.div(&hi, &l).with_sign(negative),
    ))
}

impl Context {
    /// Real Riemann zeta ζ(s) for positive s, zero and supported negative integers.
    /// The pole at 1 returns positive infinity with [`Status::DIVISION_BY_ZERO`].
    /// Positive infinity gives 1. Negative infinity signals
    /// [`Status::INVALID_OPERATION`].
    ///
    /// The series requires a finite precision. Negative even
    /// integers give zero. Negative odd integers down to −1023 use an
    /// exact Bernoulli ratio. Unsupported finite inputs and unresolved
    /// rounding return quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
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
                && m <= NEGATIVE_ODD
                && let Ok(b) = discrete::bernoulli(m + 1)
                && let Ok(factor) = Rational::new(-1, u128::from(m + 1))
            {
                return (b * factor).to_decimal(self);
            }
            return self.limit();
        }
        if *s == Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        // For s>1, ζ(s)−1 ≤ 2^(−s)(1+2/(s−1)) by integral comparison.
        if *s > Decimal::from(4 * (self.p + 8)) {
            return self.near(&Decimal::ONE, false);
        }
        // For small positive s, η(s) lies between 1/2 and
        // 1/2 + (1−2^(−s))/2. Hence −3s < ζ(s)+1/2 < 0.
        if s.adjusted() < -(self.p as i64 + 8) {
            return self.near(&half, true);
        }

        let (mut down, mut up) = contexts(self.p + 12);
        let delta = down.sub(&*s, &Decimal::ONE);
        let extra = (-delta.adjusted()).max(0) as usize;
        if extra > self.p + 24 {
            // For s>0, ζ(s) = 1/(s−1) + c(s), with 0<c(s)<1
            // by subtracting the integral on each unit interval.
            // Here the correction is below the last place of either
            // directed reciprocal, including at an exact midpoint.
            let upper = up.sub(&*s, &Decimal::ONE);
            let lo = down.div(&Decimal::ONE, &upper);
            let hi = up.div(&Decimal::ONE, &delta);
            return self
                .zeta_round(lo, hi, true)
                .unwrap_or_else(|| self.limit());
        }

        let mut p = self.p + 28;
        loop {
            if let Some((lo, hi)) = bounds(&s, p, extra)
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
