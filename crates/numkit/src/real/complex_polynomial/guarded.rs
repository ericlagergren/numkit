//! Analytic remainders under a strict lower bound on distance to a pole or cut.

use alloc::vec::Vec;

use super::{Coefficient, ComplexBallPolynomial, RealError, context, is_zero};
use crate::{Ball, Context, Decimal, real::Bounds};

/// The functions sharing one remainder bound.
enum Function {
    /// 1/P.
    Reciprocal,
    /// ln(P).
    Logarithm,
}

impl ComplexBallPolynomial {
    /// Return the reciprocal series through degree `order` and a uniform
    /// upper bound on the modulus of its analytic tail over `domain`.
    ///
    /// For each choice of input coefficients, the polynomial encloses
    /// the corresponding exact Taylor coefficients. Keep the original
    /// domain and enlarge **both** components of the polynomial image on
    /// any sub-box by the returned bound to enclose the reciprocal.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::recip_series_at`] errors including invalid order
    /// (above 64) and precision (outside 1 through 4096). Returns
    /// [`RealError::Unresolved`] if the disk test cannot exclude zero.
    /// Unrepresentable intermediate bounds propagate.
    pub fn truncated_recip_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let q = self.recip_series_at(order, precision)?;
        let bound = remainder(self, &q, Function::Reciprocal, order, domain, precision)?;
        Ok((q, bound))
    }

    /// Return the principal logarithm series through degree `order` and
    /// a uniform upper bound on the modulus of its analytic tail over
    /// `domain`. Apply the bound as in [`Self::truncated_recip_on`].
    ///
    /// The disk test requires the bound on variation from the constant box
    /// on the disk covering `domain` to be strictly below its distance from the
    /// closed nonpositive real axis. A box away from the cut may still
    /// fail this sufficient condition.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::ln_series_at`] errors including invalid order
    /// (above 64) and precision (outside 1 through 4096). Returns
    /// [`RealError::Unresolved`] for an inconclusive disk test.
    /// Unrepresentable intermediate bounds propagate.
    pub fn truncated_ln_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let q = self.ln_series_at(order, precision)?;
        let bound = remainder(self, &q, Function::Logarithm, order, domain, precision)?;
        Ok((q, bound))
    }
}

/// Bounds on |z|.
pub(super) fn modulus(z: &Coefficient, cx: &mut Context) -> Result<Bounds, RealError> {
    Ok(z.abs_with(cx)?.interval_with(cx)?)
}

/// Bounds on |cₖ| rᵏ for each k ≥ 1.
pub(super) fn variation(
    p: &ComplexBallPolynomial,
    r: &Bounds,
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    let mut terms = Vec::with_capacity(p.coefficients.len());
    let mut power = Bounds::singleton(Decimal::ONE)?;
    for c in p.coefficients.iter().rev().skip(1) {
        power = power.mul_with(r, cx)?;
        terms.push(modulus(c, cx)?.mul_with(&power, cx)?);
    }
    Ok(terms)
}

/// Bound the minimum distance to the closed nonpositive real axis.
pub(super) fn cut_distance(c: &Coefficient, cx: &mut Context) -> Result<Bounds, RealError> {
    if c.re.center() <= c.re.radius() {
        // The real interval reaches the cut's horizontal extent.
        let projected = Coefficient::new(Ball::new(Decimal::ZERO, Decimal::ZERO)?, c.im.clone());
        modulus(&projected, cx)
    } else {
        modulus(c, cx)
    }
}

/// Bound the omitted terms over the disk that covers `domain`.
fn remainder(
    p: &ComplexBallPolynomial,
    q: &ComplexBallPolynomial,
    function: Function,
    order: usize,
    domain: &Coefficient,
    precision: usize,
) -> Result<Decimal, RealError> {
    let mut out = context(precision, order)?;
    if p.degree_bound() == 0 || is_zero(domain) {
        return Ok(Decimal::ZERO);
    }
    let cx = &mut Context::new(precision + 24).map_err(|_| RealError::Limit)?;
    let log = matches!(function, Function::Logarithm);
    let constant = p.coefficients.last().ok_or(RealError::Domain)?;
    let mut gap = if log {
        cut_distance(constant, cx)?
    } else {
        modulus(constant, cx)?
    };
    let r = modulus(domain, cx)?;
    let inputs = variation(p, &r, cx)?;
    for term in &inputs {
        gap = gap.sub_with(term, cx)?;
    }
    if gap.as_bounds().0 <= &Decimal::ZERO {
        return Err(RealError::Unresolved);
    }

    // The reciprocal residual 1 − P Q vanishes through degree n.
    // For log use P′ − P Q′, zero through degree n−1. P′ alone covers
    // all i > n with integrated weight one, even when Q is zero.
    let leading = if log {
        Bounds::singleton(Decimal::ONE)?
    } else {
        modulus(q.coefficients.last().ok_or(RealError::Unresolved)?, cx)?
    };
    let retained = variation(q, &r, cx)?;
    let mut sum = Bounds::singleton(Decimal::ZERO)?;
    for (k, a) in inputs.iter().enumerate() {
        let i = k + 1;
        if i > order {
            sum = a.mul_add_with(&leading, &sum, cx)?;
        }
        for (l, b) in retained.iter().enumerate().skip(order.saturating_sub(i)) {
            if log {
                // Integrate j t^(i+j−1) from 0 to 1.
                let j = l + 1;
                let factor = Bounds::singleton(Decimal::from(j))?;
                let divisor = Bounds::singleton(Decimal::from(i + j))?;
                let weight = factor.div_with(&divisor, cx)?;
                let product = a.mul_with(b, cx)?;
                sum = product.mul_add_with(&weight, &sum, cx)?;
            } else {
                sum = a.mul_add_with(b, &sum, cx)?;
            }
        }
    }
    Ok(sum.div_with(&gap, &mut out)?.into_bounds().1)
}
