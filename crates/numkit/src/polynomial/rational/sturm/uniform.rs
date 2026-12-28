//! Bracket the uniform error of a given approximant by exact level tests.

mod quotient;

use alloc::vec::Vec;
use core::ops::{Bound::Excluded, RangeInclusive};

use super::{
    super::{clear_denominators, common_denominator},
    Rational, RationalPolynomial, signed_chain, variations,
};
use crate::{BigInt, BigUint, ConversionError};

/// Exact magnitude without changing denominators.
fn magnitude(x: Rational) -> Rational {
    if x < Rational::ZERO { -x } else { x }
}

/// Magnitude of the constant and sum of remaining magnitudes in
/// the first-kind Chebyshev basis.
fn chebyshev_parts(f: &RationalPolynomial) -> (Rational, Rational) {
    let mut c = f.to_chebyshev();
    let constant = c.pop().map_or(Rational::ZERO, magnitude);
    let tail = c
        .into_iter()
        .fold(Rational::ZERO, |sum, x| sum + magnitude(x));
    (constant, tail)
}

/// A lower bound from the endpoints and midpoint and an upper bound
/// from |Tₖ(t)| ≤ 1 on the centered interval [−1, 1].
fn initial(f: &RationalPolynomial) -> (Rational, Rational) {
    let low = magnitude(f.evaluate(&-Rational::ONE))
        .max(magnitude(f.evaluate(&Rational::ONE)))
        .max(magnitude(f.evaluate(&Rational::ZERO)));
    let (constant, tail) = chebyshev_parts(f);
    (low, constant + tail)
}

/// Differentiate a descending integer polynomial.
fn derivative(f: &[BigInt]) -> Vec<BigInt> {
    f.iter()
        .zip((1..f.len()).rev())
        .map(|(c, i)| c * i)
        .collect()
}

/// Detect a root in (−1, 1) given nonzero endpoint values and a
/// positive multiple of the derivative.
fn interior_root(f: Vec<BigInt>, derivative: Vec<BigInt>) -> bool {
    let chain = signed_chain(f, derivative);
    variations(&chain, Excluded(&-Rational::ONE), true)
        != variations(&chain, Excluded(&Rational::ONE), false)
}

/// Test an interior level contact, including one of even multiplicity.
/// The centered polynomial and level share a positive integer scale.
/// Both endpoint magnitudes are strictly below |level|.
fn contact(f: &[BigInt], derivative: &[BigInt], level: &BigInt) -> bool {
    let mut shifted = f.to_vec();
    if let Some(c) = shifted.last_mut() {
        *c -= level;
    }
    interior_root(shifted, derivative.to_vec())
}

/// Lift a rational to a scale known to contain its denominator.
fn scaled(x: &Rational, d: &BigUint) -> BigInt {
    debug_assert_eq!(d % x.denominator(), BigUint::ZERO);
    x.numerator() * BigInt::from(d / x.denominator())
}

/// Test successive error levels. If max |f| ≥ mid, continuity from
/// an endpoint gives a contact with mid or −mid, and conversely.
fn bisect(
    f: &RationalPolynomial,
    low: &Rational,
    high: &Rational,
    steps: u32,
) -> Result<RangeInclusive<Rational>, ConversionError> {
    let d = common_denominator(f.coefficients(), 1024);
    if d.bits() > 1024 {
        return Err(ConversionError::Range);
    }
    let mut coefficients = clear_denominators(f.coefficients(), &d);
    if coefficients.iter().any(|c| c.bits() > 1024) {
        return Err(ConversionError::Range);
    }
    let degree = coefficients.len() - 1;
    // A positive multiple of every shifted polynomial's derivative.
    let derivative = derivative(&coefficients);
    // Each Chebyshev Horner step uses at most one extra factor of two
    // in the denominator. Reserve one more bit for each bisection.
    let shift = degree + steps as usize;
    for c in &mut coefficients {
        *c <<= shift;
    }
    let scale = d << shift;
    let mut lo = scaled(low, &scale);
    let mut hi = scaled(high, &scale);
    for _ in 0..steps {
        let mid = (&lo + &hi) >> 1usize;
        if contact(&coefficients, &derivative, &mid) || contact(&coefficients, &derivative, &-&mid)
        {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(Rational::from_ratio(lo, scale.clone())?..=Rational::from_ratio(hi, scale)?)
}

/// Check input limits and map [−1,1] onto the requested interval.
fn affine_map(
    target: &RationalPolynomial,
    candidate: &RationalPolynomial,
    domain: RangeInclusive<Rational>,
    steps: u32,
) -> Result<RationalPolynomial, ConversionError> {
    if steps > 128
        || target.degree().is_some_and(|n| n > 16)
        || candidate.degree().is_some_and(|n| n > 16)
    {
        return Err(ConversionError::Range);
    }
    target.check_inputs(candidate, 256)?;
    let (a, b) = domain.into_inner();
    a.check_bits(256)?;
    b.check_bits(256)?;
    if a > b {
        return Err(ConversionError::Invalid);
    }
    let half = Rational::new(1, 2)?;
    Ok(RationalPolynomial::new([
        (&b - &a) * &half,
        (&a + &b) * half,
    ]))
}

impl RationalPolynomial {
    /// Bound the maximum of `|self(x) − candidate(x)|` on a nonempty
    /// closed rational interval. This measures the supplied approximant.
    /// It does not test minimax optimality. Singleton domains are valid.
    ///
    /// At zero steps, sample the endpoints and midpoint for a lower
    /// bound. For the upper bound, map the residual to [−1, 1] and sum
    /// the absolute values of its first-kind Chebyshev coefficients.
    /// Each additional step halves the gap with at most two exact Sturm
    /// tests. Equal bounds prove the exact error. Strictly different
    /// bounds can remain even for rational maxima.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P};
    ///
    /// // Approximate x³ by x on [0, 1]. The true error is 2/(3√3).
    /// let cubic = P::new([Q::ONE, Q::ZERO, Q::ZERO, Q::ZERO]);
    /// let line = P::new([Q::ONE, Q::ZERO]);
    /// let error = cubic.uniform_error_bounds(&line, Q::ZERO..=Q::ONE, 20)?;
    /// assert!(error.start() > &Q::new(3849, 10000)?);
    /// assert!(error.end() < &Q::new(385, 1000)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] on a reversed domain.
    /// [`ConversionError::Range`] reports either degree above 16, more
    /// than 128 bisections or an input coefficient or endpoint with more
    /// than 256 bits in its reduced numerator or denominator. When the
    /// initial bounds differ and bisection is requested, the centered
    /// residual's common denominator and its integer coefficients after
    /// clearing must each fit in 1,024 bits. Intermediate integers can
    /// be larger. Each Sturm chain stores O(n²) integers for degree n.
    pub fn uniform_error_bounds(
        &self,
        candidate: &Self,
        domain: RangeInclusive<Rational>,
        steps: u32,
    ) -> Result<RangeInclusive<Rational>, ConversionError> {
        let affine = affine_map(self, candidate, domain, steps)?;
        let residual = (self - candidate).compose(&affine);
        let (low, high) = initial(&residual);
        if steps == 0 || low == high {
            return Ok(low..=high);
        }
        bisect(&residual, &low, &high, steps)
    }
}
