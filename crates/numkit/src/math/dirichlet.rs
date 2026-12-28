//! Dirichlet beta and integer-order L-values of real characters.

mod integer;

use alloc::vec::Vec;

use crate::{BigInt, BigUint, Context, ConversionError, Decimal, DecimalOperand, Interval, Status};

/// Requested significant digits for positive arguments.
const PRECISION: usize = 96;
/// Working precision after refinement.
const WORK: usize = 256;
/// Largest Euler number index for negative even arguments.
const EULER_LIMIT: u32 = 256;

/// Signed Euler numbers from sech(t) cosh(t) = 1. Each new row
/// visits only even binomial indices. The caller supplies an even n.
fn euler(n: u32) -> Decimal {
    let mut values = Vec::with_capacity(n as usize / 2);
    let mut value = BigInt::from(1);
    for i in (2..=n).step_by(2) {
        values.push(value);
        value = BigInt::ZERO;
        let mut choose = BigInt::from(1);
        for (j, previous) in (0..i).step_by(2).zip(&values) {
            value -= &choose * previous;
            choose *= (i - j) * (i - j - 1);
            choose /= (j + 1) * (j + 2);
        }
    }
    Decimal::from(value)
}

/// Enclosures of powers and the transformed sum.
type Bounds = Interval<Decimal>;
/// A working enclosure or an arithmetic limit.
type Evaluation = Result<Bounds, ConversionError>;

/// Enclose (2j+1)^(-s). Factor odd composites using the previous
/// powers, so only primes require a logarithm and exponential.
fn power(
    j: usize,
    powers: &[Bounds],
    exponent: &Bounds,
    integer: Option<u32>,
    c: &mut Context,
) -> Evaluation {
    if j == 0 {
        return Bounds::singleton(Decimal::ONE);
    }
    let k = 2 * j + 1;
    if let Some(d) = (3..=k.isqrt()).step_by(2).find(|&d| k.is_multiple_of(d)) {
        let get = |v: usize| powers.get(v / 2).ok_or(ConversionError::Range);
        return get(d)?.mul_with(get(k / d)?, c);
    }
    if let Some(n) = integer {
        let denominator = Decimal::from(BigUint::from(k).pow(n));
        return Bounds::singleton(denominator)?.recip_with(c);
    }
    Bounds::singleton(Decimal::from(k))?.pow_with(exponent, c)
}

/// Approximate 1/(1+u) for u = exp(−2t) by
/// (1−((1−2u)/3)^n)/(1+u). With even n, the residual after
/// multiplying by 3^n lies strictly between zero and one in expectation.
fn bounds(s: &Decimal, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let integer = u32::try_from(s).ok().filter(|_| s.is_integer());
    let exponent = Bounds::singleton(-s)?.round_with(c)?;
    let n = 2 * (11 * p).div_ceil(10);
    let mut weight = BigUint::from(3u8).pow(n as u32);
    let scale = Bounds::singleton(Decimal::from(weight.clone()))?;
    let mut choose = BigUint::from(1u8);
    let mut powers = Vec::with_capacity(n);
    let mut sum = Bounds::singleton(Decimal::ZERO)?;
    for j in 0..n {
        // Weight of (−u)^j is the sum of binomial(n,k) 2^k for k > j.
        weight -= &choose;
        choose *= (2 * (n - j)) as u32;
        choose /= (j + 1) as u32;
        let coefficient = Decimal::from(weight.clone()).with_sign(j % 2 == 1);
        let term = power(j, &powers, &exponent, integer, c)?;
        sum = Bounds::singleton(coefficient)?.mul_add_with(&term, &sum, c)?;
        powers.push(term);
    }
    let tail = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    let (lo, hi) = sum.add_with(&tail, c)?.div_with(&scale, c)?.into_bounds();
    // Strict for every finite s > 0, even when a correction is tiny.
    let half = Decimal::new(5, 1);
    Bounds::new(
        if lo < half { half } else { lo },
        if hi > Decimal::ONE { Decimal::ONE } else { hi },
    )
}

impl Context {
    /// Dirichlet beta β(s), the L-function for the nonprincipal character
    /// modulo four. For s > 0 this sums 1 − 3^(−s) + 5^(−s) − 7^(−s) + … .
    /// Positive infinity gives one. Negative infinity signals invalid operation.
    ///
    /// The continuation at zero gives 1/2. Negative odd integers give zero.
    /// Negative even integers through −256 use exact Euler numbers.
    /// Positive arguments support at most 96 requested digits. Unsupported
    /// finite operands, work limits and unresolved rounding return quiet NaN
    /// with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.dirichlet_beta(&Decimal::ONE).to_string(), "0.7853981634");
    /// assert_eq!(c.dirichlet_beta(&Decimal::from(2)), c.catalan());
    /// assert_eq!(c.dirichlet_beta(&Decimal::from(-4)), Decimal::new(25, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn dirichlet_beta(&mut self, s: &impl DecimalOperand) -> Decimal {
        let s = s.as_decimal();
        if let Some(nan) = self.nan(&[&s]) {
            return nan;
        }
        if s.is_infinite() {
            return if s.neg {
                self.invalid()
            } else {
                self.round(&Decimal::ONE)
            };
        }
        let half = Decimal::new(5, 1);
        if s.is_zero() {
            return self.round(&half);
        }
        if s.neg {
            if s.is_odd() {
                return self.round(&Decimal::ZERO);
            }
            if s.is_even()
                && let Ok(n) = u32::try_from(&s.abs())
                && n <= EULER_LIMIT
            {
                return self.div(&euler(n), &Decimal::from(2));
            }
            return self.limit();
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        // 0 < β(s)−1/2 = E[tanh(t)]/2 < s/2 for t ~ Gamma(s,1).
        if s.adjusted() < -(self.p as i64 + 8) {
            return self.near(&half, false);
        }
        // The alternating series gives 0 < 1−β(s) < 3^(−s).
        if *s > Decimal::from(3 * (self.p + 8)) {
            return self.near(&Decimal::ONE, true);
        }
        let mut p = self.p + 24;
        loop {
            if let Ok(interval) = bounds(&s, p) {
                let (lo, hi) = interval.as_bounds();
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
            if p == WORK {
                return self.limit();
            }
            p = (p * 2).min(WORK);
        }
    }
}
