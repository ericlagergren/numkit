//! Formal tangent quotients and their signed residuals on real intervals.
use alloc::vec::Vec;

use super::{BallPolynomial, TruncatedPolynomial, context, discarded, formal::Pair, guard_context};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

impl BallPolynomial {
    /// Enclose the coefficients of tan(P) in radians about zero through
    /// degree `order`. Use [`Self::truncated_tan_on`] for a tail bound.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if the constant cosine enclosure
    /// contains zero. Order, precision, reduction and arithmetic limits
    /// apply as for [`Self::sin_cos_series_at`].
    pub fn tan_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        self.tangent_series(order, precision, Pair::Circular)
    }

    /// Enclose the coefficients of tanh(P) about zero through degree
    /// `order`. Use [`Self::truncated_tanh_on`] for a tail bound.
    ///
    /// # Errors
    ///
    /// Propagates order, precision, reduction and arithmetic limits of
    /// [`Self::sinh_cosh_series_at`] and the series division.
    pub fn tanh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        self.tangent_series(order, precision, Pair::Hyperbolic)
    }

    /// Enclose tan(P(x)) in radians on a closed real interval. The
    /// retained polynomial is [`Self::tan_series_at`]. A finite residual
    /// bounds the signed tail. No complex disk of convergence is assumed.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds, RealError};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let d = Bounds::new(Decimal::ZERO, Decimal::new(25, 2))?;
    /// let t = x.truncated_tan_on(5, &d, 16)?;
    /// assert!(t.bounds_at(16, 0)?.contains(Decimal::ZERO));
    /// // The segment from zero to 2 crosses π/2.
    /// let beyond = Bounds::singleton(Decimal::from(2))?;
    /// assert_eq!(x.truncated_tan_on(5, &beyond, 16), Err(RealError::Unresolved));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if a Bernstein enclosure of P
    /// and a cosine range cannot exclude a pole between zero and the
    /// entire domain. Propagates [`Self::tan_series_at`] and arithmetic
    /// limits, including failures of [`Self::truncated_sin_cos_on`].
    pub fn truncated_tan_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.tangent_model(order, domain, precision, Pair::Circular)
    }

    /// Enclose tanh(P(x)) on a closed real interval. The retained
    /// polynomial is [`Self::tanh_series_at`]. The signed residual uses
    /// cosh ≥ 1 on the entire real line. This bounds the error of a
    /// finite prefix even outside the series' radius of convergence.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::tanh_series_at`] and arithmetic limits. The
    /// growth bound from [`Self::truncated_sinh_cosh_on`] may overflow
    /// even though the function is bounded.
    pub fn truncated_tanh_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.tangent_model(order, domain, precision, Pair::Hyperbolic)
    }

    /// Form the quotient using up to 24 extra digits of paired coefficients.
    fn tangent_series(
        &self,
        order: usize,
        precision: usize,
        pair: Pair,
    ) -> Result<Self, RealError> {
        let mut out = context(precision, order)?;
        let mut work = guard_context(&out)?;
        let (s, c) = self.pair_series(order, work.precision(), pair)?;
        let cosine = c.terms(order, &mut work)?;
        let q = divide(&s, &cosine, order, pair, &mut work)?;
        Self::from_terms(q, &mut out)
    }

    /// Bound the finite product residual and both analytic tails.
    fn tangent_model(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
        pair: Pair,
    ) -> Result<TruncatedPolynomial, RealError> {
        let mut out = context(precision, order)?;
        let mut work = guard_context(&out)?;
        let factor =
            if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero()) {
                None
            } else {
                Some(self.secant(domain, pair, &mut work)?)
            };
        let (s, c) = self.truncated_pair(order, domain, work.precision(), pair)?;
        let cosine = c.polynomial.terms(order, &mut work)?;
        let q = divide(&s.polynomial, &cosine, order, pair, &mut work)?;
        let tail = if let Some(factor) = factor {
            // S and C are the exact prefixes, Q the formal quotient.
            // S − CQ cancels through order n, leaving −(CQ)_{>n}.
            let high = discarded(&cosine, &q, order, domain, &mut work)?;
            let mut value = Bounds::singleton(Decimal::ZERO)?;
            for a in q.iter().rev() {
                value = value.mul_add_with(domain, a, &mut work)?;
            }
            // (S + εs) − (C + εc)Q = εs − (CQ)_{>n} − εc Q.
            let rest = s.tail.sub_with(&high, &mut work)?;
            let error = value.try_neg()?.mul_add_with(&c.tail, &rest, &mut work)?;
            error.mul_with(&factor, &mut work)?.round_with(&mut out)?
        } else {
            Bounds::singleton(Decimal::ZERO)?
        };
        Ok(TruncatedPolynomial {
            polynomial: Self::from_terms(q, &mut out)?,
            tail,
            domain: domain.clone(),
        })
    }

    /// Enclose the reciprocal of the true denominator along every
    /// segment from zero. Hyperbolic cosine needs no range test.
    fn secant(&self, domain: &Bounds, pair: Pair, cx: &mut Context) -> Result<Bounds, RealError> {
        if matches!(pair, Pair::Hyperbolic) {
            return Ok(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
        }
        let path = Bounds::singleton(Decimal::ZERO)?.hull(domain.clone());
        let SetImage::Defined(range) =
            RealSet::from(path).polynomial_at(self.coefficients(), cx.precision(), 1)?
        else {
            return Err(RealError::Unresolved);
        };
        let SetImage::Defined(cos) = RealSet::from(range).cos_at(cx.precision())? else {
            return Err(RealError::Unresolved);
        };
        if cos.contains_zero() {
            return Err(RealError::Unresolved);
        }
        Ok(Bounds::singleton(Decimal::ONE)?.div_with(&cos, cx)?)
    }
}

/// Solve C Q = S coefficient by coefficient, including normalized
/// prefixes whose high terms or whose entire numerator are zero.
fn divide(
    sine: &BallPolynomial,
    cosine: &[Bounds],
    order: usize,
    pair: Pair,
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    let (constant, tail) = cosine.split_first().ok_or(RealError::Unresolved)?;
    let mut divisor = constant.clone();
    if matches!(pair, Pair::Hyperbolic) && divisor.as_bounds().0 < &Decimal::ONE {
        // Recentring an uncertain constant as a ball can widen it below one.
        divisor = Bounds::new(Decimal::ONE, divisor.into_bounds().1)?;
    }
    if divisor.contains_zero() {
        return Err(RealError::Unresolved);
    }
    let s = sine.terms(order, cx)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let mut q = Vec::new();
    q.try_reserve_exact(order + 1)
        .map_err(|_| RealError::Limit)?;
    for n in 0..=order {
        let mut sum = zero.clone();
        for (ci, tj) in tail.iter().zip(q.iter().rev()) {
            sum = ci.mul_add_with(tj, &sum, cx)?;
        }
        let diff = s.get(n).unwrap_or(&zero).sub_with(&sum, cx)?;
        let mut term = diff.div_with(&divisor, cx)?;
        if n == 0 && matches!(pair, Pair::Hyperbolic) {
            // The constant is a real tanh even for very broad inputs.
            term = term
                .intersection(Bounds::new(-Decimal::ONE, Decimal::ONE)?)
                .ok_or(RealError::Unresolved)?;
        }
        q.push(term);
    }
    Ok(q)
}
