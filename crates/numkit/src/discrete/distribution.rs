//! Exact binomial probabilities using integer weights.

use alloc::vec::Vec;

use super::{BigUint, ConversionError, Rational, binomial};

/// Number of successes in independent trials with one rational success probability.
///
/// The support is 0 through n, reduced to a single point if n = 0 or
/// the success probability is zero or one. Integer weights share the
/// denominator of the probability raised to the number of trials.
/// A cumulative probability or quantile takes at most n + 1 terms and
/// stores a constant number of big integers. No rounded CDF is used to
/// choose the quantile. Convert the final probabilities with
/// [`Rational::to_decimal`] when a rounded decimal is needed.
///
/// ```
/// use numkit::{Rational, discrete::Binomial};
/// let b = Binomial::new(3, Rational::new(1, 2)?)?;
/// assert_eq!(b.pmf(2)?, Rational::new(3, 8)?);
/// assert_eq!(b.cdf(1)?, Rational::new(1, 2)?);
/// assert_eq!(b.sf(2)?, Rational::new(1, 8)?);
/// assert_eq!(b.quantile(&Rational::new(1, 2)?)?, 1);
/// assert_eq!(b.isf(&Rational::new(1, 8)?)?, 2);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone)]
pub struct Binomial {
    /// Number of trials.
    n: u32,
    /// Success weight.
    success: BigUint,
    /// Failure weight.
    failure: BigUint,
    /// Common denominator for the distribution.
    total: BigUint,
}

impl Binomial {
    /// Former trial count limit, retained for source compatibility.
    /// [`Self::new`] accepts larger `u32` trial counts within available memory.
    pub const MAX_TRIALS: u32 = 4096;
    /// Former denominator bit budget, retained for source compatibility.
    /// Inputs and distributions are no longer capped at this width.
    pub const MAX_BITS: u64 = 65536;

    /// Construct the distribution for n trials, with success probability p.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for p outside [0, 1] and
    /// [`ConversionError::Range`] if the common denominator `dⁿ` exceeds
    /// integer storage or cannot be reserved. Later allocations during
    /// `BigUint::pow` or tail summation can still exhaust memory.
    pub fn new(n: u32, p: Rational) -> Result<Self, ConversionError> {
        if p < Rational::ZERO || p > Rational::ONE {
            return Err(ConversionError::Invalid);
        }
        let (numerator, denominator) = p.into_parts();
        let success = numerator.into_parts().1;
        let failure = &denominator - &success;
        let total = if n == 0 || denominator == BigUint::ONE {
            BigUint::ONE
        } else {
            // If d = 2^(b - 1), (d^n).bits() == (b - 1) * n + 1. Otherwise d < 2^b
            // so (d^n).bits() <= b * n.
            let bits = denominator.bits();
            let upper_bits = if denominator.trailing_zeros() == Some(bits - 1) {
                u128::from(bits - 1) * u128::from(n) + 1
            } else {
                u128::from(bits) * u128::from(n)
            };
            let limit = if cfg!(target_pointer_width = "32") {
                (isize::MAX as u128 / size_of::<u32>() as u128) * u128::from(u32::BITS)
            } else {
                u128::from(u64::MAX)
            };
            if upper_bits > limit {
                return Err(ConversionError::Range);
            }
            let words =
                usize::try_from(upper_bits.div_ceil(64)).map_err(|_| ConversionError::Range)?;
            if words > 1 << 16 {
                let mut probe = Vec::<u64>::new();
                probe
                    .try_reserve_exact(words)
                    .map_err(|_| ConversionError::Range)?;
            }
            denominator.pow(n)
        };
        Ok(Self {
            n,
            success,
            failure,
            total,
        })
    }

    /// Number of independent trials.
    pub const fn trials(&self) -> u32 {
        self.n
    }

    /// The first and last counts with positive probability, inclusive.
    pub fn support(&self) -> (u32, u32) {
        if self.n == 0 || self.success == BigUint::ZERO {
            (0, 0)
        } else if self.failure == BigUint::ZERO {
            (self.n, self.n)
        } else {
            (0, self.n)
        }
    }

    /// Exact probability of k successes. Counts outside the support have zero mass.
    ///
    /// # Errors
    ///
    /// Propagates any failure to construct the binomial coefficient or ratio.
    pub fn pmf(&self, k: i64) -> Result<Rational, ConversionError> {
        let Ok(k) = u32::try_from(k) else {
            return Ok(Rational::ZERO);
        };
        if k > self.n {
            return Ok(Rational::ZERO);
        }
        if self.success == BigUint::ZERO {
            return Ok(if k == 0 {
                Rational::ONE
            } else {
                Rational::ZERO
            });
        }
        if self.failure == BigUint::ZERO {
            return Ok(if k == self.n {
                Rational::ONE
            } else {
                Rational::ZERO
            });
        }
        let weight = binomial(self.n, k)? * self.success.pow(k) * self.failure.pow(self.n - k);
        Rational::from_ratio(weight.into(), self.total.clone())
    }

    /// If upper is true, count failures instead of successes. The recurrence
    /// is only used on a nondegenerate law, so the divisor is positive.
    fn weights(&self, upper: bool) -> impl Iterator<Item = BigUint> + '_ {
        let (a, b) = if upper {
            (&self.failure, &self.success)
        } else {
            (&self.success, &self.failure)
        };
        let mut w = b.pow(self.n);
        (0..=self.n).map(move |k| {
            if k > 0 {
                // C(n,k-1) a^(k-1) b^(n-k+1) contains b. The remaining
                // product is divisible by k by the binomial recurrence.
                w /= b;
                w *= self.n - k + 1;
                w /= k;
                w *= a;
            }
            w.clone()
        })
    }

    /// Sum a tail directly even when the opposite tail is close to one.
    fn tail(&self, k: i64, upper: bool) -> Result<Rational, ConversionError> {
        let (min, max) = self.support();
        if k < i64::from(min) {
            return Ok(if upper { Rational::ONE } else { Rational::ZERO });
        }
        if k >= i64::from(max) {
            return Ok(if upper { Rational::ZERO } else { Rational::ONE });
        }
        let k = u32::try_from(k).map_err(|_| ConversionError::Range)?;
        let count = if upper { self.n - k } else { k + 1 };
        let sum: BigUint = self.weights(upper).take(count as usize).sum();
        Rational::from_ratio(sum.into(), self.total.clone())
    }

    /// Cumulative probability P(X ≤ k).
    ///
    /// # Errors
    ///
    /// Propagates any failure to construct the resulting ratio.
    pub fn cdf(&self, k: i64) -> Result<Rational, ConversionError> {
        self.tail(k, false)
    }

    /// Strict survival probability P(X > k).
    ///
    /// # Errors
    ///
    /// Propagates any failure to construct the resulting ratio.
    pub fn sf(&self, k: i64) -> Result<Rational, ConversionError> {
        self.tail(k, true)
    }

    /// First support point k for which P(X ≤ k) ≥ q. At zero and one
    /// the result is the lower and upper support endpoint respectively.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] outside [0, 1].
    pub fn quantile(&self, q: &Rational) -> Result<u32, ConversionError> {
        self.inverse(q, false)
    }

    /// First support point k for which P(X > k) ≤ q.
    ///
    /// At zero and one the result is the upper and lower support endpoint
    /// respectively. Accumulation starts at the upper endpoint, so a small
    /// tail probability can be supplied directly, including at a jump.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] outside [0, 1].
    pub fn isf(&self, q: &Rational) -> Result<u32, ConversionError> {
        self.inverse(q, true)
    }

    /// Search cumulative integer weights from either end of the support.
    fn inverse(&self, q: &Rational, upper: bool) -> Result<u32, ConversionError> {
        if q < &Rational::ZERO || q > &Rational::ONE {
            return Err(ConversionError::Invalid);
        }
        let (min, max) = self.support();
        if min == max || q == &Rational::ZERO {
            return Ok(if upper { max } else { min });
        }
        if q == &Rational::ONE {
            return Ok(if upper { min } else { max });
        }
        let denominator = q.denominator();
        let scaled = q.numerator().magnitude() * &self.total;
        let target = if upper {
            // Descending through k, stop when P(X ≥ k) first exceeds q.
            // Equality at k means the next lower count still qualifies.
            scaled / denominator + 1u32
        } else {
            // Ascending through k, stop when P(X ≤ k) first reaches q.
            (scaled + &denominator - 1u32) / denominator
        };
        let mut sum = BigUint::ZERO;
        for (offset, w) in (0..self.n).zip(self.weights(upper)) {
            sum += w;
            if sum >= target {
                return Ok(if upper { self.n - offset } else { offset });
            }
        }
        Ok(if upper { min } else { max })
    }
}
