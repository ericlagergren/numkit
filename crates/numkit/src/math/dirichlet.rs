//! Dirichlet beta and L-values of real characters.

mod integer;
mod real;

use alloc::vec::Vec;

use crate::{BigInt, BigUint, Context, ConversionError, Decimal, Interval, Operand, Status};

/// Signed Euler numbers from sech(t) cosh(t) = 1. Each new row
/// visits only even binomial indices. Rejects odd indices.
fn euler(n: usize) -> Result<Decimal, ConversionError> {
    if !n.is_multiple_of(2) {
        return Err(ConversionError::Invalid);
    }
    let m = n / 2;
    if m > 1 {
        // For j >= 2, |E_{2j}| > 2 (2j)! (2/pi)^(2j+1) * (26/27) >= 2^j,
        // so E_0, ..., E_{2m-2} require at least m(m-1)/2 bits before workspace.
        let count = m as u128;
        let bytes = usize::try_from((count * (count - 1)).div_ceil(16))
            .map_err(|_| ConversionError::Range)?;
        Vec::<u8>::new()
            .try_reserve_exact(bytes)
            .map_err(|_| ConversionError::Range)?;
    }
    let mut values = Vec::new();
    values
        .try_reserve_exact(m)
        .map_err(|_| ConversionError::Range)?;
    let mut value = BigInt::from(1);
    for k in 1..=m {
        values.push(value);
        value = BigInt::ZERO;
        let mut choose = BigInt::from(1);
        for (idx, previous) in values.iter().enumerate() {
            value -= &choose * previous;
            let num_even = 2 * (k - idx);
            let den_odd = 2 * idx + 1;
            choose *= num_even;
            choose /= den_odd;
            choose *= num_even - 1;
            choose /= den_odd + 1;
        }
    }
    Ok(Decimal::from(value))
}

/// Enclosures of powers and the transformed sum.
type Bounds = Interval<Decimal>;
/// A working enclosure or an arithmetic limit.
type Evaluation = Result<Bounds, ConversionError>;

/// Number of transformed series terms for working precision `p`.
/// Requires `2 * n` to fit in `usize` so cached base indices `2 * j + 1` never wrap.
fn term_count(p: usize) -> Option<usize> {
    // Dividing a checked usize by ten leaves room for 4 times the ceiling.
    Some(2 * p.checked_mul(11)?.div_ceil(10))
}

/// Reserve the odd-base power table and probe its minimum limb footprint
/// before building `3^n` weights.
fn reserve_powers(powers: &mut Vec<Bounds>, p: usize) -> Option<usize> {
    if p > Context::MAX_PRECISION || !crate::coeff::fits(p as u64) {
        return None;
    }
    let n = term_count(p)?;
    powers.clear();
    if p > 38 {
        let limb_bytes = (n as u128) * 2 * ((p / 19) as u128) * 8;
        if limb_bytes >= 1 << 20 {
            let bytes = usize::try_from(limb_bytes).ok()?;
            Vec::<u8>::new().try_reserve_exact(bytes).ok()?;
        }
    }
    powers.try_reserve_exact(n).ok()?;
    Some(n)
}

/// Enclose (2j+1)^(-s). Factor odd composites using the previous
/// powers, so only primes require repeated squaring or a logarithm and exponential.
fn power(
    j: usize,
    powers: &[Bounds],
    exponent: &Bounds,
    integer: Option<usize>,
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
    if let Some(mut exp) = integer {
        let mut base = Bounds::singleton(Decimal::from(k))?;
        if exp == 1 {
            return base.recip_with(c);
        }
        let mut product = Bounds::singleton(Decimal::ONE)?;
        while exp != 0 {
            if exp % 2 != 0 {
                product = product.mul_with(&base, c)?;
            }
            exp >>= 1;
            if exp != 0 {
                base = base.square_with(c)?;
            }
        }
        return Bounds::singleton(Decimal::ONE)?.div_with(&product, c);
    }
    Bounds::singleton(Decimal::from(k))?.pow_with(exponent, c)
}

/// Approximate 1/(1+u) for u = exp(−2t) by
/// (1−((1−2u)/3)^n)/(1+u). With even n, the residual after
/// multiplying by 3^n lies strictly between zero and one in expectation.
fn bounds(s: &Decimal, p: usize, n: usize, powers: &mut Vec<Bounds>) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let integer = usize::try_from(s).ok();
    let exponent = Bounds::singleton(-s)?.round_with(c)?;
    let mut weight = num_traits::Pow::pow(BigUint::from(3u8), n);
    let scale = Bounds::singleton(Decimal::from(weight.clone()))?;
    let mut choose = BigUint::from(1u8);
    powers.clear();
    let mut sum = Bounds::singleton(Decimal::ZERO)?;
    for j in 0..n {
        // Weight of (−u)^j is the sum of binomial(n,k) 2^k for k > j.
        weight -= &choose;
        choose *= 2usize;
        choose *= n - j;
        choose /= j + 1;
        let coefficient = Decimal::from(weight.clone()).with_sign(j % 2 == 1);
        let term = power(j, powers, &exponent, integer, c)?;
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
    /// Negative even integers use exact signed Euler numbers when their
    /// index and workspace fit. Positive arguments require finite precision
    /// and room to refine the series. Unsupported finite operands, work
    /// limits and unresolved rounding return quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.dirichlet_beta(&Decimal::ONE).to_string(), "0.7853981634");
    /// assert_eq!(c.dirichlet_beta(&Decimal::from(2)), c.catalan());
    /// assert_eq!(c.dirichlet_beta(&Decimal::from(-4)), Decimal::new(25, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn dirichlet_beta(&mut self, s: &impl Operand) -> Decimal {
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
                && let Ok(n) = usize::try_from(&s.abs())
                && let Ok(value) = euler(n)
            {
                return self.div(&value, &Decimal::from(2));
            }
            return self.limit();
        }
        if !self.refinable() {
            return self.limit();
        }
        // For s > 0, β(s) − 1/2 = E[tanh(T)]/2 < s/2 for T ~ Gamma(s, 1).
        // When s < 10^(-p - 1), 0 < β(s) − 1/2 < 0.05 * 10^(-p) < 0.5 * 10^(-p),
        // strictly below the next grid point or midpoint above 1/2.
        if s.adjusted() < -(self.p as i64 + 1) {
            return self.near(&half, false);
        }
        // The alternating series gives 0 < 1 − β(s) < 3^(-s). Since 3^21 > 10^10,
        // s >= 2.1 * (p + 1) implies 3^(-s) < 10^(-p - 1) < 0.5 * 10^(-p),
        // strictly above the largest grid point or midpoint below 1.
        let threshold = (self.p as u128 + 1) * 21;
        if *s >= Decimal::raw(false, crate::Small(threshold), -1) {
            return self.near(&Decimal::ONE, true);
        }
        // Context's precision limit leaves room for guard digits and doubling.
        let mut p = self.p + 24;
        if p > Self::MAX_PRECISION {
            return self.limit();
        }
        let mut powers = Vec::new();
        loop {
            let Some(n) = reserve_powers(&mut powers, p) else {
                return self.limit();
            };
            let Ok(interval) = bounds(&s, p, n, &mut powers) else {
                return self.limit();
            };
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
            if p == Self::MAX_PRECISION {
                return self.limit();
            }
            p = (2 * p).min(Self::MAX_PRECISION);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Context, ConversionError, Decimal, Vec, bounds, euler, reserve_powers, term_count,
    };

    #[test]
    fn coarse_series_respects_the_global_beta_bounds() -> Result<(), ConversionError> {
        // A coarse series straddles the endpoint when beta is very close
        // to one half or one. The underlying value is strictly between them.
        let half = Decimal::new(5, 1);
        let p = 4;
        let mut powers = Vec::new();
        let n = reserve_powers(&mut powers, p).ok_or(ConversionError::Range)?;

        let (lo, hi) = bounds(&Decimal::new(1, 20), p, n, &mut powers)?.into_bounds();
        assert_eq!(lo, half);
        assert!(half < hi && hi < Decimal::ONE);

        let (lo, hi) = bounds(&Decimal::from(100), p, n, &mut powers)?.into_bounds();
        assert_eq!(hi, Decimal::ONE);
        assert!(half < lo && lo < Decimal::ONE);
        Ok(())
    }

    #[test]
    fn checked_indices_and_storage_preflight() {
        assert_eq!(term_count(0), Some(0));
        assert_eq!(term_count(10), Some(22));
        assert_eq!(term_count(usize::MAX), None);
        assert_eq!(term_count(usize::MAX / 11 + 1), None);
        assert_eq!(term_count(usize::MAX / 4 + 1), None);

        let mut powers = Vec::new();
        assert_eq!(reserve_powers(&mut powers, Context::MAX_PRECISION), None);
        assert_eq!(reserve_powers(&mut powers, usize::MAX), None);

        assert_eq!(euler(0), Ok(Decimal::ONE));
        assert_eq!(euler(1), Err(ConversionError::Invalid));
        assert_eq!(euler(usize::MAX - 1), Err(ConversionError::Range));
    }
}
