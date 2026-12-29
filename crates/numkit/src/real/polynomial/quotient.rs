//! Taylor remainders with polynomial denominators.

use alloc::vec::Vec;

use super::{BallPolynomial, TruncatedPolynomial, context, discarded, guard_context};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// The two functions modeled here.
enum Operation {
    /// 1/P.
    Reciprocal,
    /// ln(P).
    Logarithm,
}

impl BallPolynomial {
    /// Enclose the reciprocal of this finite polynomial on `domain`.
    /// The result adds a signed analytic remainder to the coefficient
    /// balls of [`Self::recip_series_at`]. The denominator may have
    /// either sign but must stay away from zero throughout the interval
    /// joining zero to `domain`.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let p = BallPolynomial::new(&[
    ///     Ball::new(-Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?;
    /// let model = p.truncated_recip_on(3, &domain, 16)?;
    /// // 1/(1−x) − (1 + x + x² + x³) = x⁴/(1−x).
    /// assert_eq!(model.tail(), &Bounds::new(Decimal::ZERO, Decimal::new(125, 3))?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates errors of [`Self::recip_series_at`] and interval arithmetic.
    /// Returns [`RealError::Unresolved`] if a Bernstein enclosure on the
    /// path from zero cannot exclude a pole after one subdivision.
    pub fn truncated_recip_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.quotient_model(Operation::Reciprocal, order, domain, precision)
    }

    /// Enclose the natural logarithm of this finite polynomial on
    /// `domain`. The result adds a signed analytic remainder to the
    /// coefficient balls of [`Self::ln_series_at`]. The input must be
    /// strictly positive throughout the interval joining zero to `domain`.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let p = BallPolynomial::new(&[one.clone(), one])?;
    /// let domain = Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?;
    /// let model = p.truncated_ln_on(1, &domain, 16)?;
    /// // On [0, 1/2], −x²/2 ≤ ln(1+x) − x ≤ 0.
    /// assert_eq!(model.tail(), &Bounds::new(Decimal::new(-125, 3), Decimal::ZERO)?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates errors of [`Self::ln_series_at`] and interval arithmetic.
    /// Returns [`RealError::Unresolved`] if a Bernstein enclosure on the
    /// path from zero cannot prove positivity after one subdivision.
    pub fn truncated_ln_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.quotient_model(Operation::Logarithm, order, domain, precision)
    }

    /// Coefficients through `order` and a tail over `domain`.
    fn quotient_model(
        &self,
        operation: Operation,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        let mut output = context(precision, order)?;
        let polynomial = match operation {
            Operation::Reciprocal => self.recip_series_at(order, precision)?,
            Operation::Logarithm => self.ln_series_at(order, precision)?,
        };
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            zero
        } else {
            let mut cx = guard_context(&output)?;
            // The formal method has already checked the sign at zero.
            // A connected enclosure excluding zero proves the same sign
            // for every coefficient choice and every intermediate point.
            let range = self.path_range(domain, cx.precision())?;
            if range.contains_zero() {
                return Err(RealError::Unresolved);
            }
            let a = self.all_terms(&mut cx)?;
            let q = polynomial.terms(order, &mut cx)?;
            let error = match operation {
                Operation::Reciprocal => {
                    // 1/P − Q = (1 − P Q) / P. The low powers cancel exactly.
                    discarded(&a, &q, order, domain, &mut cx)?
                        .try_neg()?
                        .div_with(&range, &mut cx)?
                }
                Operation::Logarithm => {
                    derivative_error(&a, &a, &q, order, domain, &range, &mut cx)?
                }
            };
            error.round_with(&mut output)?
        };
        Ok(TruncatedPolynomial {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }

    /// Bernstein enclosure on the real segments from zero to the domain.
    pub(super) fn path_range(
        &self,
        domain: &Bounds,
        precision: usize,
    ) -> Result<Bounds, RealError> {
        let path = RealSet::from(Bounds::singleton(Decimal::ZERO)?.hull(domain.clone()));
        let SetImage::Defined(range) = path.polynomial_at(self.coefficients(), precision, 1)?
        else {
            return Err(RealError::Unresolved);
        };
        Ok(range)
    }
}

/// For F' = P'/D and its order n prefix Q, the numerator of
/// (F − Q)' = (P' − D Q')/D starts at degree n for each exact input.
/// For k > n, integrate its degree k−1 term along t ↦ tx. The
/// coefficient of x^k then has a factor ∫₀¹ k t^(k−1)/D(tx) dt,
/// a weighted average enclosed by 1/range separately for every k.
pub(super) fn derivative_error(
    a: &[Bounds],
    d: &[Bounds],
    q: &[Bounds],
    n: usize,
    domain: &Bounds,
    range: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let zero = Bounds::singleton(Decimal::ZERO)?;
    // All nonconstant inputs here satisfy degree(P) ≤ degree(D).
    // Store only degrees k = n+1, ..., n+degree(D) of x D Q'.
    let mut high = Vec::new();
    high.try_reserve_exact(d.len() - 1)
        .map_err(|_| RealError::Limit)?;
    high.resize(d.len() - 1, zero.clone());
    for (j, qj) in q.iter().enumerate().skip(1) {
        let factor = qj.mul_with(&Bounds::singleton(Decimal::from(j))?, cx)?;
        for (slot, di) in high.iter_mut().zip(d.iter().skip(n + 1 - j)) {
            *slot = factor.mul_add_with(di, slot, cx)?;
        }
    }
    let mut result = zero.clone();
    for (offset, term) in high.iter().enumerate().rev() {
        let k = n + 1 + offset;
        let scaled = term.div_with(&Bounds::singleton(Decimal::from(k))?, cx)?;
        let coefficient = a.get(k).unwrap_or(&zero).sub_with(&scaled, cx)?;
        result = result.mul_add_with(domain, &coefficient.div_with(range, cx)?, cx)?;
    }
    let power = domain.powi_with(i32::try_from(n + 1).map_err(|_| RealError::Limit)?, cx)?;
    Ok(result.mul_with(&power, cx)?)
}
