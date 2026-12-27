//! Analytic exponential remainder on a closed complex argument box.

use alloc::vec::Vec;

use numkit::{Context, Decimal};

use super::{Coefficient, ComplexBallPolynomial, RealError, context, is_zero};
use crate::Bounds;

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
    /// use numkit_real::ComplexBallPolynomial;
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
        let mut out = context(precision, order)?;
        let q = self.exp_series_at(order, precision)?;
        if self.degree_bound() == 0 || is_zero(domain) {
            return Ok((q, Decimal::ZERO));
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let r = magnitude(domain, &mut work)?;
        let bound = residual(self, &q, order, &r, &mut work, &mut out)?;
        Ok((q, bound))
    }
}

fn magnitude(z: &Coefficient, cx: &mut Context) -> Result<Bounds, RealError> {
    let upper = z.abs_with(cx)?.interval_with(cx)?.into_bounds().1;
    Ok(Bounds::singleton(upper)?)
}

// Let E = exp(P) − Q. Then E' = P'E + (P'Q − Q') and E(0) = 0.
// For a fixed choice of coefficients, the residual vanishes through
// degree n−1. Integrate the remaining powers along t ↦ tz.
fn residual(
    p: &ComplexBallPolynomial,
    q: &ComplexBallPolynomial,
    order: usize,
    r: &Bounds,
    work: &mut Context,
    out: &mut Context,
) -> Result<Decimal, RealError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    let mut power = one.clone();
    let mut weighted = Vec::with_capacity(q.coefficients.len());
    for (j, c) in q.coefficients.iter().rev().enumerate() {
        if j != 0 {
            power = power.mul_with(r, work)?;
        }
        weighted.push(magnitude(c, work)?.mul_with(&power, work)?);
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
    // |exp(P(z) − P(tz))| ≤ exp(Σ |aᵢ| rⁱ) for 0 ≤ t ≤ 1, i ≥ 1.
    let amplification = growth.exp_with(work)?;
    Ok(amplification.mul_with(&sum, out)?.into_bounds().1)
}
