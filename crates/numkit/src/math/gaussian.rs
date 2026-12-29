//! Guarded arbitrary-precision error functions.
use num_traits::{Signed, ToPrimitive};

use super::{Arg, Op, Work};
use crate::{BigInt, Context, Decimal, Operand};

mod normal;

/// Levels of the tail fraction that leave a relative error below 2^-bits.
///
/// Level k contracts the relative width of an enclosure by k/(2z + k), since
/// the denominators are at least x = sqrt(z). The product over n levels is
/// 1 / binomial(2z + n, n). Its reciprocal is accumulated from below.
pub(super) fn tail_levels(z: u64, bits: usize) -> u64 {
    // Fewer than 2^33 levels and terms leave room for one more factor. A
    // smaller z only asks for more levels.
    let twice = 2 * u128::from(z.min(1 << 32));
    let (mut n, mut width, mut used) = (0u64, 1u128 << 64, 0);
    while used <= bits {
        n += 1;
        width = width * (twice + u128::from(n)) / u128::from(n);
        let shift = 63 - width.leading_zeros() as usize;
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

    /// Evaluate the positive tail without subtracting from one.
    fn positive_tail(&self, x: &BigInt, z: &BigInt, square: u64) -> Decimal {
        let exp = self.exp(&-z);
        let scale = self.tail_scale(x, square);
        // An integer times a fraction keeps the exponent of the integer.
        let mut value = Decimal::from(self.mul(&BigInt::from(exp.coefficient()), &scale));
        value.exp = exp.exp;
        value
    }
}

impl Context {
    /// Gaussian error function. Irrational results use guard digits.
    pub fn erf(&mut self, x: &impl Operand) -> Decimal {
        self.gaussian(&x.as_decimal(), false)
    }
    /// Complementary error function with a separate positive-tail path.
    pub fn erfc(&mut self, x: &impl Operand) -> Decimal {
        self.gaussian(&x.as_decimal(), true)
    }

    /// Select the working precision before any expansion of the input.
    fn gaussian(&mut self, x: &Decimal, complement: bool) -> Decimal {
        if let Some(q) = self.nan(&[x]) {
            return q;
        }
        if x.is_zero() {
            return if complement {
                Decimal::ONE
            } else {
                self.round(x)
            };
        }
        let direct_tail = complement && !x.neg;
        let limit = if complement {
            Decimal::from(if x.neg { 2 } else { 0 })
        } else {
            Decimal::ONE.with_sign(x.neg)
        };
        if x.is_infinite() {
            return limit;
        }
        if self.exact || self.p + 32 > self.math_places() {
            return self.limit();
        }
        if complement && x.adjusted() < -(self.p as i64 + 5) {
            return self.near(&Decimal::ONE, !x.neg);
        }
        if x.adjusted() >= 10 {
            return if direct_tail {
                self.extreme(false, false)
            } else {
                self.near(&limit, complement || !x.neg)
            };
        }
        // Explicit budgets can also cap the extra places needed by 1-erf.
        // Preserve those decisions on the original guarded path.
        if self.p <= 70
            && self.work_limit.is_none()
            && let Some(y) = self.quick(Arg::new(x).map(|a| Op::Gaussian(a, complement)), false)
        {
            return y;
        }
        let Some(mut w) = self.math_work(0) else {
            return Decimal::NAN;
        };
        let mut a = w.fixed(x).abs();
        let mut z = w.mul(&a, &a);
        let square = (&z >> w.bits()).to_u64().unwrap_or(u64::MAX);
        if !direct_tail && square > 3 * (self.p as u64 + 8) {
            return self.near(&limit, complement || !x.neg);
        }
        if square >= w.places as u64 {
            let y = w.positive_tail(&a, &z, square);
            if direct_tail {
                return self.approximate(y, false);
            }
            let adjustment = if complement || !x.neg { -y } else { y };
            return self.add(&limit, &adjustment);
        }
        if direct_tail {
            // Cancellation in 1-erf(x) costs about x²/log(10) digits.
            let Some(extra) = self.math_work(square as usize / 2 + 4) else {
                return Decimal::NAN;
            };
            w = extra;
            a = w.fixed(x).abs();
            z = w.mul(&a, &a);
        }
        let factor = w.erf_factor(&z);
        if complement {
            let v = w.mul(&a, &factor);
            let y = if x.neg { w.one() + v } else { w.one() - v };
            self.approximate(w.decimal(&y), false)
        } else {
            let k = w.decimal(&factor);
            let y = Decimal::raw(x.neg, x.coeff.mul(&k.coeff), x.exp + k.exp);
            self.approximate(y, false)
        }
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
