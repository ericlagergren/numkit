//! Analytic exponential, sine and cosine remainders on a closed complex argument box.

use alloc::vec::Vec;

use super::{Coefficient, ComplexBallPolynomial, RealError, context, is_zero};
use crate::{Context, Decimal, real::Bounds};

impl ComplexBallPolynomial {
    /// Return the formal exponential through degree `order` and a uniform
    /// upper bound on the modulus of its analytic remainder over `domain`.
    ///
    /// For each choice of input coefficients, the polynomial encloses
    /// the corresponding exact Taylor coefficients. The separate bound
    /// covers the omitted terms. To enclose exp(self(z)), evaluate the
    /// polynomial on a sub-box of `domain` and enlarge **both** components
    /// by the returned bound. Keep the domain for this check.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Context, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let z = Complex::new(one, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[z.clone(), Complex::new(zero.clone(), zero)])?;
    /// let (q, bound) = f.truncated_exp_on(8, &z, 16)?;
    /// let pad = Ball::new(Decimal::ZERO, bound)?;
    /// let error = Complex::new(pad.clone(), pad);
    /// let image = q.evaluate_at(&z, 16)?.add_with(&error, &mut Context::new(16)?)?;
    /// assert!(image.im.contains(&Decimal::ZERO));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for orders above 64 or precision
    /// outside 1 through 4096 digits. Propagates [`Self::exp_series_at`]
    /// failures, uncertified exponentials and unrepresentable intermediate
    /// or final bounds.
    pub fn truncated_exp_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let q = self.exp_series_at(order, precision)?;
        let bound = residual(self, &[&q], order, domain, precision)?;
        Ok((q, bound))
    }

    /// Return the sine and cosine series in radians through degree `order`
    /// and a uniform bound on the joint Euclidean norm of their tails.
    ///
    /// For each choice of input coefficients and z in `domain`, the
    /// returned bound covers sqrt(|sin(P(z)) − S(z)|² + |cos(P(z)) − C(z)|²)
    /// for the corresponding exact Taylor polynomials S and C. Their
    /// coefficients are enclosed by the first two results, respectively.
    /// As for [`Self::truncated_exp_on`], keep the original domain.
    /// Enlarge **both** components of either polynomial image by the
    /// full bound when enclosing values on a sub-box.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for orders above 64 or precision
    /// outside 1 through 4096 digits. Propagates [`Self::sin_cos_series_at`]
    /// failures, uncertified exponentials and unrepresentable bounds.
    pub fn truncated_sin_cos_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Self, Decimal), RealError> {
        let (sin, cos) = self.sin_cos_series_at(order, precision)?;
        let bound = residual(self, &[&sin, &cos], order, domain, precision)?;
        Ok((sin, cos, bound))
    }
}

/// Upper bound on |z|.
fn magnitude(z: &Coefficient, cx: &mut Context) -> Result<Bounds, RealError> {
    let upper = z.abs_with(cx)?.interval_with(cx)?.into_bounds().1;
    Ok(Bounds::singleton(upper)?)
}

/// Sum the integrated residual terms of an exponential or sine/cosine prefix.
/// Write J for the identity (exponential) or (u,v) ↦ (v,−u) (sine/cosine).
/// For the exact Taylor prefix Q, E' = P' J E + (P' J Q − Q') and E(0) = 0.
/// The residual vanishes through degree n−1. Integrate along t ↦ tz.
fn residual(
    p: &ComplexBallPolynomial,
    series: &[&ComplexBallPolynomial],
    order: usize,
    domain: &Coefficient,
    precision: usize,
) -> Result<Decimal, RealError> {
    let out = &mut context(precision, order)?;
    if p.degree_bound() == 0 || is_zero(domain) {
        return Ok(Decimal::ZERO);
    }
    let work = &mut Context::new(precision + 24).map_err(|_| RealError::Limit)?;
    let r = &magnitude(domain, work)?;
    let one = Bounds::singleton(Decimal::ONE)?;
    let mut power = one.clone();
    let len = series
        .iter()
        .map(|q| q.coefficients.len())
        .max()
        .unwrap_or(0);
    let mut weighted = Vec::with_capacity(len);
    for j in 0..len {
        if j != 0 {
            power = power.mul_with(r, work)?;
        }
        // The two series may have different degrees. Align by power
        // and bound the vector norm by the sum of component moduli.
        let mut bound = Bounds::singleton(Decimal::ZERO)?;
        for q in series {
            if let Some(c) = q.coefficients.iter().nth_back(j) {
                bound = bound.add_with(&magnitude(c, work)?, work)?;
            }
        }
        weighted.push(bound.mul_with(&power, work)?);
    }

    let mut growth = Bounds::singleton(Decimal::ZERO)?;
    let mut sum = growth.clone();
    power = one;
    for (i, a) in p.coefficients.iter().rev().enumerate().skip(1) {
        power = power.mul_with(r, work)?;
        if is_zero(a) {
            continue;
        }
        let term = magnitude(a, work)?.mul_with(&power, work)?;
        growth = growth.add_with(&term, work)?;
        let factor = Bounds::singleton(Decimal::from(i))?;
        let first = (order + 1).saturating_sub(i);
        for (j, b) in weighted.iter().enumerate().skip(first) {
            // ∫₀¹ i t^(i+j−1) dt = i/(i+j). Include j = 0 when i > n.
            let divisor = Bounds::singleton(Decimal::from(i + j))?;
            let weight = factor.div_with(&divisor, work)?;
            let product = term.mul_with(b, work)?;
            sum = product.mul_add_with(&weight, &sum, work)?;
        }
    }
    if sum.as_bounds().1.is_zero() {
        return Ok(Decimal::ZERO);
    }
    // ||exp((P(z) − P(tz)) J)||₂ ≤ exp(Σ |aᵢ| rⁱ) as ||J||₂ = 1.
    let amplification = growth.exp_with(work)?;
    Ok(amplification.mul_with(&sum, out)?.into_bounds().1)
}
