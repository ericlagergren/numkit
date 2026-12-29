//! Directed error functions and private estimates for inverse iteration.

use super::Work;
use crate::{BigInt, Context, Decimal, Operand};

mod normal;

/// Levels of the tail fraction that leave a relative error below 2^-bits.
///
/// Level k contracts the relative width of an enclosure by k/(2z + k), since
/// the denominators are at least x = sqrt(z). The product over n levels is
/// 1 / binomial(2z + n, n). Its reciprocal is accumulated from below.
pub(super) fn tail_levels(z: u64, bits: usize) -> u64 {
    // Retain 60 bits below the leading bit to leave room for a u64
    // index and twice the square. Truncating z only increases the depth.
    let twice = 2 * u128::from(z.min(u64::MAX / 4));
    let (mut n, mut width, mut used) = (0u64, 1u128 << 60, 0);
    while used <= bits {
        n += 1;
        width = width * (twice + u128::from(n)) / u128::from(n);
        let shift = 67 - width.leading_zeros() as usize;
        width >>= shift;
        used += shift;
    }
    n
}

impl Work {
    /// Evaluate erf(x)/x directly. Factoring out x preserves tiny inputs.
    pub(crate) fn erf_factor(&self, z: &BigInt) -> BigInt {
        let mut term = self.one();
        let mut sum = term.clone();
        for n in 1u64.. {
            term = -self.mul(&term, z) / n;
            let part = &term / (2 * n + 1);
            if part == BigInt::ZERO {
                break;
            }
            sum += part;
        }
        self.div(&(sum * 2), &self.sqrt(&self.pi()))
    }

    /// Denominator D in erfc(x) = exp(−x²)/(√π D). Callers switch
    /// to the fraction only for x² at least half the working precision,
    /// so its depth grows at most linearly with that precision.
    fn tail_denominator(&self, x: &BigInt, square: u64) -> BigInt {
        let mut d = x.clone();
        // k*U²/(2*d) has the same truncation as the scaled division.
        // Decrement its numerator in place rather than rebuilding both
        // scaled operands at every level.
        let levels = tail_levels(square, self.bits());
        let step = self.one() << (self.bits() - 1);
        let mut numerator = &step * levels;
        for _ in 0..levels {
            d = x + &numerator / d;
            numerator -= &step;
        }
        d
    }

    /// The positive tail with its exponential factor removed.
    pub(crate) fn tail_scale(&self, x: &BigInt, square: u64) -> BigInt {
        let d = self.tail_denominator(x, square);
        self.div(&self.one(), &self.mul(&self.sqrt(&self.pi()), &d))
    }
}

impl Context {
    /// Gaussian error function.
    pub fn erf(&mut self, x: &impl Operand) -> Decimal {
        self.erf_certified(&x.as_decimal())
    }

    /// Complementary error function with a separate positive-tail path.
    pub fn erfc(&mut self, x: &impl Operand) -> Decimal {
        self.erfc_certified(&x.as_decimal())
    }
}

#[cfg(test)]
mod tests {
    use super::tail_levels;
    use crate::BigUint;

    /// Compare the bound with exact binomials.
    #[test]
    fn levels() {
        for bits in [65, 180, 400, 1000] {
            for z in [bits as u64 / 4, 300, 1600, 90_000, 1 << 32, u64::MAX] {
                let n = tail_levels(z, bits);
                let (mut binomial, mut before) = (BigUint::from(1u8), BigUint::ZERO);
                for k in 1..=n {
                    before = binomial.clone();
                    binomial = binomial * (2 * u128::from(z) + u128::from(k)) / k;
                }
                assert!(binomial.bits() > bits as u64, "{z} {bits}");
                // Truncation costs at most one level. A larger z is capped.
                if z <= 1 << 32 {
                    assert!(before.bits() <= bits as u64 + 1, "{z} {bits}");
                }
            }
        }
    }
}
