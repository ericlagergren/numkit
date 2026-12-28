//! Maximum error of a rational approximation on a pole-free interval.

use alloc::{vec, vec::Vec};
use core::ops::RangeInclusive;

use num_integer::Integer;

use super::{
    RationalPolynomial, affine_map, chebyshev_parts, clear_denominators, common_denominator,
    derivative, interior_root, magnitude,
};
use crate::{BigInt, ConversionError, Rational};

/// Integer polynomials for the centered error R/Q, descending in degree.
struct Pair {
    /// Centered numerator of the error.
    residual: Vec<BigInt>,
    /// Centered denominator, scaled by the same positive integer.
    denominator: Vec<BigInt>,
}

impl Pair {
    /// Clear denominators jointly so the quotient is unchanged.
    fn new(r: &RationalPolynomial, q: &RationalPolynomial) -> Result<Self, ConversionError> {
        let d = common_denominator(r.coefficients(), 256)
            .lcm(&common_denominator(q.coefficients(), 256));
        if d.bits() > 256 {
            return Err(ConversionError::Range);
        }
        let residual = clear_denominators(r.coefficients(), &d);
        let denominator = clear_denominators(q.coefficients(), &d);
        if residual.iter().chain(&denominator).any(|x| x.bits() > 256) {
            return Err(ConversionError::Range);
        }
        Ok(Self {
            residual,
            denominator,
        })
    }

    /// Does the error attain ±level? The denominator is known to be
    /// zero-free and the trial magnitude exceeds both endpoint samples.
    fn reaches(&self, level: &Rational) -> bool {
        let n = level.numerator();
        let d = BigInt::from(level.denominator());
        let contact = |n: &BigInt| {
            let len = self.residual.len().max(self.denominator.len());
            let mut f = vec![BigInt::ZERO; len];
            for (c, x) in f.iter_mut().rev().zip(self.residual.iter().rev()) {
                *c = &d * x;
            }
            for (c, x) in f.iter_mut().rev().zip(self.denominator.iter().rev()) {
                *c -= n * x;
            }
            // Degree may drop, including all the way to a nonzero constant.
            let zeros = f.iter().take_while(|x| **x == BigInt::ZERO).count();
            f.drain(..zeros);
            let df = derivative(&f);
            interior_root(f, df)
        };
        contact(&n) || contact(&-n)
    }

    /// Given a strictly positive seed at least as large as the sample
    /// bound, find a certified upper bound with at most 32 trials.
    fn expand(
        &self,
        mut low: Rational,
        seed: Rational,
    ) -> Result<(Rational, Rational), ConversionError> {
        let seed = seed.max(low.clone());
        let mut high = &seed + &seed;
        for _ in 0..32 {
            if !self.reaches(&high) {
                return Ok((low, high));
            }
            low = high;
            high = &low + &low;
        }
        Err(ConversionError::Range)
    }

    /// Halve the proved bracket, keeping any exact contact on the low side.
    fn refine(
        &self,
        (mut low, mut high): (Rational, Rational),
        steps: u32,
    ) -> Result<RangeInclusive<Rational>, ConversionError> {
        if low != high {
            let half = Rational::new(1, 2)?;
            for _ in 0..steps {
                let mid = (&low + &high) * &half;
                if self.reaches(&mid) {
                    low = mid;
                } else {
                    high = mid;
                }
            }
        }
        Ok(low..=high)
    }
}

/// Bound |R/Q| after centering. Reject even removable discontinuities.
fn bounds(
    r: &RationalPolynomial,
    q: &RationalPolynomial,
    steps: u32,
) -> Result<RangeInclusive<Rational>, ConversionError> {
    let mut low = Rational::ZERO;
    for t in [-Rational::ONE, Rational::ZERO, Rational::ONE] {
        let value = r.evaluate(&t).checked_div(&q.evaluate(&t))?;
        low = low.max(magnitude(value));
    }
    if r.coefficients().len() <= 1 && q.coefficients().len() <= 1 {
        return Ok(low.clone()..=low);
    }
    let pair = Pair::new(r, q)?;
    let (constant, tail) = chebyshev_parts(q);
    if constant <= tail && interior_root(pair.denominator.clone(), derivative(&pair.denominator)) {
        return Err(ConversionError::DivisionByZero);
    }
    if r.is_zero() {
        return Ok(Rational::ZERO..=Rational::ZERO);
    }
    let (a, b) = chebyshev_parts(r);
    let norm = a + b;
    let initial = if constant > tail {
        (low, norm.checked_div(&(constant - tail))?)
    } else {
        // Positive even when the three samples of the numerator vanish.
        pair.expand(low, norm.checked_div(&(constant + tail))?)?
    };
    pair.refine(initial, steps)
}

impl RationalPolynomial {
    /// Bound the maximum of `|self(x) − numerator(x)/denominator(x)|`
    /// over a nonempty closed rational interval. A denominator zero
    /// anywhere on the interval invalidates the supplied quotient, even
    /// when it could be canceled. Singleton domains are allowed.
    ///
    /// At zero steps the bracket uses samples, Chebyshev bounds and, if
    /// necessary, exact level tests while doubling an upper guess. Each
    /// additional step halves the gap with at most two Sturm chains.
    /// Scaling both supplied polynomials by the same nonzero rational
    /// preserves the bounds when the input limits hold.
    ///
    /// For a [Padé approximant](Self::pade), the error is relative to
    /// this finite polynomial only. Any Taylor tail needs its own bound.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P};
    ///
    /// let f = P::new([Q::new(1, 2)?, Q::ONE, Q::ONE]);
    /// let (p, q) = f.pade(1, 1)?;
    /// // The error magnitude on [0,1] is x³/(4−2x).
    /// let b = f.quotient_error_bounds(&p, &q, Q::ZERO..=Q::ONE, 8)?;
    /// assert_eq!(b, Q::new(1, 2)?..=Q::new(1, 2)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for reversed endpoints and
    /// [`ConversionError::DivisionByZero`] for a detected denominator
    /// zero. [`ConversionError::Range`] reports exceeded work limits.
    ///
    /// - Input degrees and the degree of `self × denominator` are at
    ///   most 16. Each reduced input component has at most 256 bits.
    ///   The bisection budget is at most 128.
    /// - Normalize the denominator to monic form, scaling the numerator
    ///   with it. Center the error numerator and denominator on [−1,1].
    ///   Unless both are constant, their joint common denominator and
    ///   all cleared coefficients must fit in 256 bits each.
    /// - When the denominator's constant Chebyshev term fails to
    ///   dominate, at most 32 doubling trials may be used to certify
    ///   an upper bound. Intermediate integers can exceed the input limits.
    pub fn quotient_error_bounds(
        &self,
        numerator: &Self,
        denominator: &Self,
        domain: RangeInclusive<Rational>,
        steps: u32,
    ) -> Result<RangeInclusive<Rational>, ConversionError> {
        let affine = affine_map(self, numerator, domain, steps)?;
        let lead = denominator
            .coefficients()
            .first()
            .ok_or(ConversionError::DivisionByZero)?;
        if self.degree().unwrap_or(0) + denominator.degree().unwrap_or(0) > 16 {
            return Err(ConversionError::Range);
        }
        denominator.check_inputs(&Self::ZERO, 256)?;
        let p = Self::new(
            numerator
                .coefficients()
                .iter()
                .map(|x| x / lead)
                .collect::<Vec<_>>(),
        );
        let q = denominator.clone().monic();
        let r = (self * &q - p).compose(&affine);
        bounds(&r, &q.compose(&affine), steps)
    }
}
