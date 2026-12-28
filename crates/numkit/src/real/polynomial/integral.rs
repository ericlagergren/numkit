//! Signed definite integrals of finite ball polynomials and models.
use super::{BallPolynomial, DEGREE, TruncatedPolynomial, context};
use crate::{
    Context, Decimal,
    real::{Bounds, RealEndpoint, RealError},
};

impl BallPolynomial {
    /// Enclose the definite integral of this finite polynomial. Endpoints
    /// are exact decimals and may appear in either order. Each coefficient
    /// varies independently over its ball, but is fixed during integration.
    /// For a truncated approximation with an analytic remainder, use
    /// [`TruncatedPolynomial::integral_between`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for nonfinite endpoints and
    /// [`RealError::Limit`] for precision outside 1 to 4,096 digits.
    /// Propagates unrepresentable intermediate values and results.
    pub fn integral_between(
        &self,
        from: &Decimal,
        to: &Decimal,
        precision: usize,
    ) -> Result<Bounds, RealError> {
        integrate(self, Bounds::singleton(Decimal::ZERO)?, from, to, precision)
    }
}

impl TruncatedPolynomial {
    /// Enclose the integral over the full certified domain, from its
    /// lower endpoint to its upper endpoint. Includes the signed additive
    /// tail multiplied by the interval width.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let p = BallPolynomial::new(&[one.clone(), one])?;
    /// let domain = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    /// // (1+x)² = 1 + 2x plus a tail in [0,1] on this domain.
    /// let model = p.truncated_product_on(&p, 1, &domain, 16)?;
    /// let integral = model.integral_at(16)?;
    /// assert_eq!(integral, Bounds::new(Decimal::from(2), Decimal::from(3))?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates precision and arithmetic limits of [`Self::integral_between`].
    pub fn integral_at(&self, precision: usize) -> Result<Bounds, RealError> {
        let (a, b) = self.domain.as_bounds();
        self.integral_between(a, b, precision)
    }

    /// Enclose the signed integral between two points in the original
    /// domain. Reversing the endpoints negates the integral. Reducing
    /// the width reduces the contribution of the tail proportionally.
    /// Raising precision cannot refine the coefficient balls or tail.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if either endpoint lies outside
    /// the original domain. Propagates precision and arithmetic limits
    /// of [`BallPolynomial::integral_between`].
    pub fn integral_between(
        &self,
        from: &Decimal,
        to: &Decimal,
        precision: usize,
    ) -> Result<Bounds, RealError> {
        if !self.domain.contains(from.clone()) || !self.domain.contains(to.clone()) {
            return Err(RealError::Domain);
        }
        integrate(&self.polynomial, self.tail.clone(), from, to, precision)
    }
}

/// Integrate a polynomial and its tail from `from` to `to`.
fn integrate(
    polynomial: &BallPolynomial,
    tail: Bounds,
    from: &Decimal,
    to: &Decimal,
    precision: usize,
) -> Result<Bounds, RealError> {
    let mut output = context(precision, 0)?;
    if !from.is_finite() || !to.is_finite() {
        return Err(RealError::Domain);
    }
    if from == to {
        return Ok(Bounds::singleton(Decimal::ZERO)?);
    }
    let mut cx = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
    let a = Bounds::singleton(from.clone())?;
    let b = Bounds::singleton(to.clone())?;
    let width = b.sub_with(&a, &mut cx)?;
    let terms = polynomial.terms(DEGREE, &mut cx)?;
    let mut average = tail;
    if let Some((constant, higher)) = terms.split_first() {
        average = average.add_with(constant, &mut cx)?;
        if !higher.is_empty() {
            let (u, v) = if from.total_cmp_abs(to).is_gt() {
                (b, a)
            } else {
                (a, b)
            };
            let sum = u.add_with(&v, &mut cx)?;
            average = add_powers(average, higher, &u, &v, &sum, &mut cx)?;
        }
    }
    Ok(average.mul_with(&width, &mut cx)?.round_with(&mut output)?)
}

/// Add the endpoint averages of the powers above the constant.
/// For |u| ≤ |v|, let Dₖ = sum_{j=0}^k u^j v^(k−j). The average
/// of x^k is Dₖ/(k+1). Pairing consecutive powers gives
/// D₂ₘ₋₁ = (u+v) Gₘ, where Gₘ = sum_{j=0}^{m−1} u^(2j) v^(2m−2−2j).
/// D₂ₘ = v D₂ₘ₋₁ + u^(2m) adds nonnegative terms even across zero.
/// This avoids subtracting two rounded, nearly equal endpoint powers.
/// The identities hold in either order. The caller supplies a bound on
/// u + v so that a translated sum can be rounded after cancellation.
#[expect(clippy::indexing_slicing, reason = "chunks are never empty")]
pub(crate) fn add_powers<T: RealEndpoint>(
    mut average: Bounds<T>,
    higher: &[Bounds<T>],
    u: &Bounds<T>,
    v: &Bounds<T>,
    sum: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let mut geometric = Bounds::singleton(T::ONE)?;
    let mut power = geometric.clone();
    for (i, pair) in higher.chunks(2).enumerate() {
        if i != 0 {
            geometric = geometric.mul_with(v, cx)?.mul_add_with(v, &power, cx)?;
        }
        let odd = sum.mul_with(&geometric, cx)?;
        let divisor = Bounds::singleton(T::from(2 * i + 2))?;
        average = pair[0].mul_add_with(&odd.div_with(&divisor, cx)?, &average, cx)?;
        if let Some(c) = pair.get(1) {
            power = power.mul_with(u, cx)?.mul_with(u, cx)?;
            let even = v.mul_add_with(&odd, &power, cx)?;
            let divisor = Bounds::singleton(T::from(2 * i + 3))?;
            average = c.mul_add_with(&even.div_with(&divisor, cx)?, &average, cx)?;
        }
    }
    Ok(average)
}
