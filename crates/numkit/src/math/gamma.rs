//! Real gamma at caller-selected precision.
use alloc::vec::Vec;

use num_traits::Signed;

use super::{Arg, Op, Work};
use crate::{BigInt, BigUint, Coeff, Context, Decimal, Operand, Small, Status};

mod digamma;
mod log_gamma;
mod polygamma;

/// Noninteger gamma and log-gamma use a quadratic coefficient workspace.
const GAMMA_PRECISION: usize = 4096;

/// Balanced integer product of [lo, hi).
pub(crate) fn factorial(lo: u32, hi: u32) -> BigUint {
    if hi - lo <= 16 {
        return (lo..hi).map(BigUint::from).product();
    }
    let mid = lo + (hi - lo) / 2;
    factorial(lo, mid) * factorial(mid, hi)
}

impl Work {
    /// Sum of a(i) a(n-1-i) over all n values. Each pair occurs twice. The
    /// exact products are truncated once, together.
    fn mirrored(&self, a: &[BigInt]) -> BigInt {
        let (low, high) = a.split_at(a.len() / 2);
        let mut sum = BigInt::ZERO;
        for (u, v) in low.iter().zip(high.iter().rev()) {
            sum += u * v;
        }
        sum <<= 1usize;
        if high.len() > low.len()
            && let Some(middle) = high.first()
        {
            sum += middle * middle;
        }
        self.rescale(sum)
    }

    /// Stirling correction for z >= places. Normalize the absolute
    /// Bernoulli coefficients by (2π)^(2k)/(2k)!. The generating function
    /// F(t) = (t/2) cot(t/2) satisfies t F' = F - F² - t²/4.
    /// After rescaling, a1 = π²/3 and (2k+1) ak = Σ ai a(k-i).
    /// For the derivative, multiply each term by (2k−1)/z and
    /// return its magnitude with the original signs for subtraction.
    fn correction(&self, z: &BigInt, pi: &BigInt, derivative: bool) -> BigInt {
        let square = self.mul(pi, pi);
        let mut coefficients = Vec::new();
        let mut weight = self.div(&self.one(), &(self.mul(&square, z) * 4));
        if derivative {
            weight = self.div(&weight, z);
        }
        let denominator = self.mul(&square, &self.mul(z, z)) * 4;
        let mut sum = BigInt::ZERO;
        // The weight ratio is (2k-1)*2k/(2πz)^2. At k=places
        // the prefix product is below one workspace unit.
        for k in 1..=self.places {
            if weight == BigInt::ZERO {
                break;
            }
            let a = if k == 1 {
                &square / 3
            } else {
                self.mirrored(&coefficients) / (2 * k + 1)
            };
            let term = self.mul(&a, &weight);
            if k % 2 == 1 {
                sum += term;
            } else {
                sum -= term;
            }
            coefficients.push(a);
            let odd = if derivative { 2 * k + 1 } else { 2 * k - 1 };
            weight = self.div(&(weight * odd * (2 * k)), &denominator);
        }
        sum
    }

    /// Raise the argument by integer steps. Normalize the accumulated
    /// recurrence factor so its allocation remains proportional to precision.
    pub(crate) fn log_gamma_one_plus(&self, a: BigInt, pi: &BigInt, ln10: &BigInt) -> BigInt {
        let unit = self.one();
        let mut z = a + &unit;
        let mut product = unit.clone();
        let mut shift = 0u64;
        let target = &unit * self.places;
        let threshold = &unit * 1_000_000u32;
        while z < target {
            product = self.mul(&product, &z);
            if product >= threshold {
                product /= 1_000_000u32;
                shift += 6;
            }
            z += &unit;
        }
        let log_z = self.ln(&self.decimal(&z));
        let main = self.mul(&(&z - &unit / 2), &log_z) - &z;
        main + self.ln_mantissa(&(pi * 2)) / 2 + self.correction(&z, pi, false)
            - self.ln(&self.decimal(&product))
            - ln10 * shift
    }
}

impl Context {
    /// Real gamma function. Signed zero signals division by zero. Negative
    /// integers and negative infinity signal invalid operation. The noninteger
    /// path uses guard digits and by default at most 4096 requested digits because its
    /// coefficient workspace grows quadratically with precision.
    pub fn gamma(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(n) = self.nan(&[&x]) {
            return n;
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(x.neg);
        }
        if x.is_infinite() {
            return if x.neg {
                self.invalid()
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_integer() {
            if x.neg {
                return self.invalid();
            }
            if let Ok(n) = u32::try_from(x.as_ref())
                && n as usize <= self.p.saturating_add(128)
            {
                // The largest half alone can exceed the expansion budget.
                let half = n / 2;
                if half > 0 && u64::from(half) * u64::from(half.ilog10()) > self.expansion() as u64
                {
                    return self.limit();
                }
                let value = Decimal::from(factorial(1, n));
                if value.precision() > self.expansion() {
                    return self.limit();
                }
                return self.round(&value);
            }
        }
        if self.exact || self.p > self.budget(GAMMA_PRECISION) {
            return self.limit();
        }
        if *x == Decimal::new(5, 1) {
            // Gamma(1/2) = sqrt(pi), without a quadratic correction table.
            return self.refined(0, &[&x], false, |w| Some(w.decimal(&w.sqrt(&w.pi()))));
        }
        if x.adjusted() >= 18 {
            if !x.neg {
                return self.overflow(false);
            }
            let negative = !x.coeff.discard(-x.exp, false).0.odd();
            return self.extreme(negative, false);
        }
        if x.exp < 0
            && let Some(z) = self.gamma_near_integer(&x)
        {
            return z;
        }
        if !x.neg
            && self.p <= 70
            && self.work_limit.is_none()
            && !x.is_integer()
            && let Some(y) = self.quick(Arg::new(&x).map(Op::Gamma), false)
        {
            return y;
        }
        let Some(value) = self.gamma_value(&x, 16) else {
            return self.limit();
        };
        if self.certain(&value) {
            return self.approximate(value, false);
        }
        // The time grows faster than the cube of the number of places. Stop
        // well before the digits of a long operand and accept the last
        // approximation, which can then round in the wrong direction.
        let more = self.retry(16, &[&x]).min(2 * self.p + 608);
        let value = self.gamma_value(&x, more).unwrap_or(value);
        let value = self.settle(value);
        self.approximate(value, false)
    }

    /// Round the leading term of the series at the nearest integer if all
    /// others lie below its last digit. The result can be so close to a
    /// factorial or a reciprocal that no practical workspace separates them.
    ///
    /// With psi(k) the logarithmic derivative, the first two terms are
    ///
    /// - gamma(k + e) = (k-1)! (1 + psi(k) e) for k >= 1
    /// - gamma(-k + e) = (-1)^k / (k! e) (1 + psi(k+1) e) for k >= 0
    ///
    /// psi(1) = -0.577 is negative and all later values are positive. They
    /// stay below ten in the range used here.
    fn gamma_near_integer(&mut self, x: &Decimal) -> Option<Decimal> {
        let (whole, _, half) = x.coeff.discard(-x.exp, false);
        let Small(k) = whole else {
            return None;
        };
        let k = u32::try_from(k + u128::from(half.is_gt())).ok()?;
        if k as usize > self.p + 128 {
            return None;
        }
        // The distance from k is exact and has no more digits than x.
        let mut e = x.abs();
        if k != 0 {
            let mut exact = Self::UNLIMITED;
            e = exact.sub(&e, &Decimal::from(k));
        }
        // Decimal exponents can exceed usize on 32-bit targets.
        let zeros = -e.adjusted();
        if zeros <= self.p as i64 {
            return None;
        }
        e.exp += e.coeff.strip(e.precision()) as i64;
        let below = e.neg ^ x.neg;
        // Does the second term move the result away from zero?
        let outward = below == (k == 0 || (k == 1 && !x.neg));

        let pole = x.neg || k == 0;
        let factor = Coeff::from(factorial(1, k + u32::from(pole)));
        let lead = if pole {
            // For a boundary b of p+1 digits, b k! e is one or differs from
            // it by at least a unit of the product of the coefficients.
            let digits = self.p + factor.digits() + e.precision() + 4;
            if zeros <= digits as i64 {
                return None;
            }
            let divisor = factor.mul(&e.coeff);
            let places = digits + divisor.digits();
            let (q, _) = Small(1).scaled_div(&divisor, places);
            Decimal::raw(below ^ (k % 2 == 1), q, -(places as i64) - e.exp)
        } else {
            if zeros <= (self.p + factor.digits() + 4) as i64 {
                return None;
            }
            Decimal::raw(false, factor, 0)
        };
        Some(self.near(&lead, lead.neg == outward))
    }

    /// Evaluate a noninteger argument with a number of extra places.
    fn gamma_value(&mut self, x: &Decimal, extra: usize) -> Option<Decimal> {
        let w = self.math_work(extra)?;
        let (log, neg) = w.gamma_log(x, self.work_limit)?;
        Some(w.exp(&log).with_sign(neg))
    }
}

impl Work {
    /// Recurrence for positive arguments and reflection for negative ones.
    /// The logarithm and the sign of gamma are computed separately.
    fn gamma_log(&self, x: &Decimal, work_limit: Option<usize>) -> Option<(BigInt, bool)> {
        let pi = self.pi();
        let ln10 = self.ln10();
        let g = self.log_gamma_one_plus(self.fixed(x).abs(), &pi, &ln10);
        if x.neg {
            let mut guard = Context {
                p: self.places,
                work_limit,
                ..Context::DEFAULT
            };
            let sine = guard.sin_pi(x);
            if !sine.is_finite() || sine.is_zero() {
                return None;
            }
            Some((self.ln_mantissa(&pi) - self.ln(&sine) - g, sine.neg))
        } else {
            Some((g - self.ln(x), false))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Work;
    use crate::BigInt;

    /// Folding must keep every pair and count the middle value once.
    #[test]
    fn mirrored_products() {
        let w = Work::new(40);
        let values: Vec<BigInt> = (0..9i64)
            .map(|i| BigInt::from(i * i * i - 97 * i + 5) << (w.one().bits() - 3))
            .collect();
        for n in 0..=values.len() {
            let a = values.split_at(n).0;
            let exact: BigInt = a.iter().zip(a.iter().rev()).map(|(u, v)| u * v).sum();
            assert_eq!(w.mirrored(a), w.rescale(exact), "{n}");
        }
    }
}
