//! Exact polynomial minimax certificates from ordered contacts.

use core::ops::RangeInclusive;

use super::{RationalPolynomial, common_denominator};
use crate::{ConversionError, Rational, RealRootRegion};

/// Check polynomial sizes before any multiplication or factorization.
fn validate(p: &RationalPolynomial) -> Result<(), ConversionError> {
    if p.degree()
        .is_some_and(|n| n > RationalPolynomial::MAX_MINIMAX_DEGREE)
    {
        return Err(ConversionError::Range);
    }
    for c in p.coefficients() {
        c.check_bits(RationalPolynomial::MAX_MINIMAX_BITS)?;
    }
    let limit = RationalPolynomial::MAX_MINIMAX_DENOMINATOR_BITS;
    if common_denominator(p.coefficients(), limit).bits() > limit {
        return Err(ConversionError::Range);
    }
    Ok(())
}

impl RationalPolynomial {
    /// Maximum input degree. The contact polynomial has at most twice this degree.
    pub const MAX_MINIMAX_DEGREE: usize = 16;
    /// Maximum bits in either reduced component of each rational input.
    pub const MAX_MINIMAX_BITS: u64 = 512;
    /// Maximum bits in the common coefficient denominator of either polynomial.
    pub const MAX_MINIMAX_DENOMINATOR_BITS: u64 = 1024;
    /// Maximum number of bisections shared by all contact regions.
    pub const MAX_MINIMAX_STEPS: u32 = 4096;

    /// Check whether `candidate` is a best uniform approximation to
    /// `self` among real polynomials of degree at most `degree` on the
    /// closed `domain`, with maximum absolute error exactly `error`.
    ///
    /// For positive error, use exact Sturm counts to order the contacts
    /// with +error and −error. The alternation theorem requires at least
    /// `degree + 2` alternating contacts. An odd-multiplicity interior
    /// contact would cross the proposed bound.
    ///
    /// - `Ok(Some(true))` proves both optimality and the claimed error.
    /// - `Ok(Some(false))` refutes the pair. A different error could
    ///   still certify the same polynomial.
    /// - `Ok(None)` means the contact order remains unresolved after
    ///   at most `steps` bisections.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P};
    /// let f = P::new([2, 1, -1].map(Q::from_integer));
    /// let best = P::new([Q::new(7, 16)?]);
    /// let error = Q::new(25, 16)?;
    /// let domain = -Q::ONE..=Q::ONE;
    /// assert_eq!(f.certify_minimax(&best, 0, &error, domain, 0)?, Some(true));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a negative error or a
    /// domain without strictly increasing endpoints. Returns
    /// [`ConversionError::Range`] when an input polynomial exceeds
    /// [`Self::MAX_MINIMAX_DEGREE`], a rational component exceeds
    /// [`Self::MAX_MINIMAX_BITS`], a common coefficient denominator exceeds
    /// [`Self::MAX_MINIMAX_DENOMINATOR_BITS`] or the step budget exceeds
    /// [`Self::MAX_MINIMAX_STEPS`].
    pub fn certify_minimax(
        &self,
        candidate: &Self,
        degree: usize,
        error: &Rational,
        domain: RangeInclusive<Rational>,
        steps: u32,
    ) -> Result<Option<bool>, ConversionError> {
        if steps > Self::MAX_MINIMAX_STEPS {
            return Err(ConversionError::Range);
        }
        for x in [domain.start(), domain.end(), error] {
            x.check_bits(Self::MAX_MINIMAX_BITS)?;
        }
        if domain.start() >= domain.end() || error < &Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        validate(self)?;
        validate(candidate)?;
        if candidate.degree().is_some_and(|n| n > degree) {
            return Ok(Some(false));
        }
        // If the target is admissible, only exact equality can be optimal.
        // In particular this handles constant residuals of ±error.
        if self.degree().is_none_or(|n| n <= degree) || error == &Rational::ZERO {
            return Ok(Some(error == &Rational::ZERO && self == candidate));
        }

        let residual = self - candidate;
        let level = Self::new([error.clone()]);
        let positive = &residual - &level;
        let contacts = &positive * (residual + level);
        // Only order matters. A single root anywhere in an open region
        // is already isolated. Endpoint contacts are separate points.
        let width = domain.end() - domain.start();
        let report = contacts.isolate_real_roots(domain.clone(), &width, steps)?;
        // degree < self.degree() ≤ MAX_MINIMAX_DEGREE here.
        let required = degree + 2;
        if report.count.distinct < required {
            return Ok(Some(false));
        }
        if !report.is_complete() {
            return Ok(None);
        }

        let positive = positive
            .real_root_counter()
            .ok_or(ConversionError::Invalid)?;
        let mut last = None;
        let mut runs = 0;
        for region in report.regions {
            let endpoint = matches!(
                &region,
                RealRootRegion::Exact { root, .. }
                    if root == domain.start() || root == domain.end()
            );
            if !endpoint && !region.count().with_multiplicity.is_multiple_of(2) {
                return Ok(Some(false));
            }
            // The two factors are coprime since error > 0. A single
            // distinct root therefore belongs to exactly one factor.
            let sign = positive.count(region.bounds()).distinct != 0;
            if last != Some(sign) {
                last = Some(sign);
                runs += 1;
            }
        }
        // Opposite contacts force a point with residual zero between
        // them. No odd interior root means residual² − error² cannot
        // change sign, so the error bound holds on the entire domain.
        Ok(Some(runs >= required))
    }
}
