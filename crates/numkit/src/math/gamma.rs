//! Real gamma at caller-selected precision.
#[cfg(feature = "special")]
use alloc::vec::Vec;

use directed::Function;

#[cfg(feature = "special")]
use super::Work;
use super::constants::{Bounds, circle};
#[cfg(feature = "special")]
use crate::BigInt;
use crate::{BigUint, Coeff, Context, Decimal, Operand, Small, Status, coeff::fits};

mod digamma;
mod directed;
mod log_gamma;
#[cfg(feature = "special")]
mod polygamma;

/// Balanced integer product of [lo, hi).
pub(crate) fn factorial(lo: u32, hi: u32) -> BigUint {
    if hi - lo <= 16 {
        return (lo..hi).map(BigUint::from).product();
    }
    let mid = lo + (hi - lo) / 2;
    factorial(lo, mid) * factorial(mid, hi)
}

#[cfg(feature = "special")]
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
    /// integers and negative infinity signal invalid operation. At one half,
    /// round an enclosure of √π. Other inputs use directed Stirling bounds,
    /// recurrence and reflection. Very close boundaries may require
    /// arbitrarily many digits.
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
                // Every factor of (n−1)! has at most as many digits as n.
                if !fits(u64::from(n - 1) * u64::from(n.ilog10() + 1)) {
                    return self.limit();
                }
                return self.round(&Decimal::from(factorial(1, n)));
            }
        }
        if *x == Decimal::new(5, 1) {
            // Bound π in units of 10^(-2p) so integer square roots
            // enclose Γ(1/2) in units of 10^(-p).
            return self.constant(|p| {
                let pi = circle(2 * p, 1, 1);
                Bounds {
                    lo: pi.lo.sqrt(),
                    hi: pi.hi.sqrt() + 1u8,
                }
            });
        }
        if !self.refinable() {
            return self.limit();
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
        self.directed_gamma(&x, Function::Gamma).0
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
    /// are less than 1 + ln(2^32) by the harmonic sum bound.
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
        let factor = Coeff::from(factorial(1, k.checked_add(u32::from(pole))?));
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
}

#[cfg(all(test, feature = "special"))]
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
