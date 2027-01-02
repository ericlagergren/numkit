//! Half powers of a positive polynomial via 2P F′ = ±P′ F.
use alloc::vec::Vec;

use super::{BallPolynomial, TruncatedPolynomial, context, guard_context};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

/// Choose the exponent σ/2.
#[derive(Clone, Copy)]
pub(super) enum Root {
    /// σ = 1.
    Direct,
    /// σ = −1.
    Reciprocal,
}

impl BallPolynomial {
    /// Enclose the Taylor coefficients of the positive square root of P
    /// about zero through degree `order`. Requires a strictly positive
    /// constant term. For a tail bound see [`Self::truncated_sqrt_on`].
    ///
    /// # Errors
    ///
    /// A nonpositive constant interval gives [`RealError::Domain`], even
    /// for the zero polynomial. If positivity is uncertain the result is
    /// [`RealError::Unresolved`]. Returns [`RealError::Limit`] for
    /// unsupported order, precision, or storage. Arithmetic limits propagate.
    pub fn sqrt_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        self.root_series(order, precision, Root::Direct)
    }

    /// Enclose the Taylor coefficients of 1/√P about zero through degree
    /// `order`. Requires a strictly positive constant term. For a tail
    /// bound see [`Self::truncated_recip_sqrt_on`].
    ///
    /// # Errors
    ///
    /// As for [`Self::sqrt_series_at`], including unrepresentable bounds.
    pub fn recip_sqrt_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        self.root_series(order, precision, Root::Reciprocal)
    }

    /// Enclose √P on a closed interval using [`Self::sqrt_series_at`]
    /// and a signed additive tail. The input must stay strictly positive
    /// on the entire real segment from zero to each point in the domain.
    /// The retained polynomial need not stay positive.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let p = BallPolynomial::new(&[one.clone(), one])?;
    /// let d = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    /// // sqrt(1 + x) is at most 1 + x/2 on [0,1].
    /// let model = p.truncated_sqrt_on(1, &d, 16)?;
    /// assert!(model.tail().as_bounds().1 <= &Decimal::ZERO);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates [`Self::sqrt_series_at`] and arithmetic limits. If
    /// one Bernstein subdivision cannot prove positivity on the path,
    /// returns [`RealError::Unresolved`].
    pub fn truncated_sqrt_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.root_model(order, domain, precision, Root::Direct)
    }

    /// Enclose 1/√P using [`Self::recip_sqrt_series_at`] and a signed
    /// additive tail. The same strictly positive real path is required
    /// as for [`Self::truncated_sqrt_on`].
    ///
    /// # Errors
    ///
    /// As for [`Self::truncated_sqrt_on`], including unrepresentable bounds.
    pub fn truncated_recip_sqrt_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        self.root_model(order, domain, precision, Root::Reciprocal)
    }

    /// Divide each nonconstant coefficient by a₀ before multiplying by
    /// the root. This cancels a common polynomial scale early.
    fn normalized_root_terms(
        &self,
        degree: usize,
        cx: &mut Context,
    ) -> Result<(Bounds, Vec<Bounds>), RealError> {
        let mut terms = self.terms(degree, cx)?.into_iter();
        let constant = terms.next().ok_or(RealError::Domain)?;
        let (lo, hi) = constant.as_bounds();
        if *hi <= Decimal::ZERO {
            return Err(RealError::Domain);
        }
        if *lo <= Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        let rest_len = terms.len();
        let mut rest = Vec::new();
        rest.try_reserve_exact(rest_len)
            .map_err(|_| RealError::Limit)?;
        for a in terms {
            rest.push(a.div_with(&constant, cx)?);
        }
        Ok((constant, rest))
    }

    /// Solve for the successive coefficients using the logarithmic derivative.
    fn root_series(&self, order: usize, precision: usize, root: Root) -> Result<Self, RealError> {
        let mut output = context(precision, order)?;
        let mut cx = guard_context(&output)?;
        let (constant, a) = self.normalized_root_terms(order, &mut cx)?;
        let initial = constant.sqrt_with(&mut cx)?;
        let q_len = if a.is_empty() { 1 } else { order + 1 };
        let mut q = Vec::new();
        q.try_reserve_exact(q_len).map_err(|_| RealError::Limit)?;
        q.push(match root {
            Root::Direct => initial,
            Root::Reciprocal => Bounds::singleton(Decimal::ONE)?.div_with(&initial, &mut cx)?,
        });
        if !a.is_empty() {
            for k in 1..=order {
                q.push(root.coefficient(&a, &q, k, &mut cx)?);
            }
        }
        Self::from_terms(q, &mut output)
    }

    /// Integrate the residual with a separate weight for each high power.
    fn root_model(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
        root: Root,
    ) -> Result<TruncatedPolynomial, RealError> {
        let mut output = context(precision, order)?;
        let polynomial = self.root_series(order, precision, root)?;
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            zero
        } else {
            let mut cx = guard_context(&output)?;
            let range = self.path_range(domain, cx.precision())?;
            if range.as_bounds().0 <= &Decimal::ZERO {
                return Err(RealError::Unresolved);
            }
            let (constant, a) = self.normalized_root_terms(self.degree_bound(), &mut cx)?;
            let q = polynomial.terms(order, &mut cx)?;
            // The integrating factor is a₀ F(x)/(P(tx)F(tx)). For the
            // reciprocal root this is a₀/√(P(x)P(tx)), in a₀/range.
            let mut factor = constant.div_with(&range, &mut cx)?;
            if matches!(root, Root::Direct) {
                let r = range.sqrt_with(&mut cx)?;
                factor = factor.mul_with(&r.div_with(&r, &mut cx)?, &mut cx)?;
            }
            let mut sum = zero;
            let top = order.checked_add(a.len()).ok_or(RealError::Limit)?;
            for k in (order + 1..=top).rev() {
                let term = root
                    .coefficient(&a, &q, k, &mut cx)?
                    .mul_with(&factor, &mut cx)?;
                sum = sum.mul_add_with(domain, &term, &mut cx)?;
            }
            if sum.is_singleton() && sum.contains_zero() {
                sum
            } else {
                let power = domain.powi_with(
                    i32::try_from(order + 1).map_err(|_| RealError::Limit)?,
                    &mut cx,
                )?;
                sum.mul_with(&power, &mut cx)?.round_with(&mut output)?
            }
        };
        Ok(TruncatedPolynomial {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }
}

impl Root {
    /// Sum (σi − 2j)(aᵢ/a₀)qⱼ/(2k) for i ≥ 1 and i+j=k. For the
    /// prefix this gives qₖ. For k above the order it is the residual
    /// coefficient before applying the integrating factor. The slice a
    /// starts at degree one and q at degree zero.
    #[expect(clippy::indexing_slicing, reason = "the skip gives j < q.len()")]
    pub(super) fn coefficient(
        self,
        a: &[Bounds],
        q: &[Bounds],
        k: usize,
        cx: &mut Context,
    ) -> Result<Bounds, RealError> {
        let mut sum = Bounds::singleton(Decimal::ZERO)?;
        for (index, ai) in a.iter().enumerate().take(k).skip(k.saturating_sub(q.len())) {
            let i = index + 1;
            let j = k - i;
            let i_signed = i64::try_from(i).map_err(|_| RealError::Limit)?;
            let j_signed = i64::try_from(j).map_err(|_| RealError::Limit)?;
            let slope = match self {
                Self::Direct => i_signed,
                Self::Reciprocal => -i_signed,
            };
            let weight = j_signed
                .checked_mul(2)
                .and_then(|v| slope.checked_sub(v))
                .ok_or(RealError::Limit)?;
            if weight != 0 {
                let term = q[j].mul_with(&Bounds::singleton(Decimal::from(weight))?, cx)?;
                sum = ai.mul_add_with(&term, &sum, cx)?;
            }
        }
        let two_k = k.checked_mul(2).ok_or(RealError::Limit)?;
        Ok(sum.div_with(&Bounds::singleton(Decimal::from(two_k))?, cx)?)
    }
}
