//! Real inverse tangent prefixes and signed tails from the derivative.
use alloc::vec::Vec;

use super::{
    BallPolynomial, TruncatedPolynomial, context, convolve, guard_context,
    quotient::derivative_error,
};
use crate::{
    Context, Decimal,
    real::{
        Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series::Inverse, taylor,
    },
};

impl BallPolynomial {
    /// Enclose the coefficients of atan(P) in radians about zero through
    /// degree `order`. Use [`Self::truncated_atan_on`] for a tail bound.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for unsupported order, precision,
    /// or storage. Propagates arithmetic and evaluation limits.
    pub fn atan_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let zero = Bounds::singleton(Decimal::ZERO)?;
        Ok(self.truncated_atan_on(order, &zero, precision)?.polynomial)
    }

    /// Enclose the coefficients of atanh(P) about zero through degree
    /// `order`. Use [`Self::truncated_atanh_on`] for a tail bound.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if the constant enclosure misses
    /// (−1, 1) and [`RealError::Unresolved`] for a partial overlap.
    /// Even a valid constant can round onto a pole when projected at
    /// up to `precision + 24` digits (capped at `Context::MAX_PRECISION`).
    /// More precision may resolve the overlap.
    /// Shares the limits of [`Self::atan_series_at`].
    pub fn atanh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        let zero = Bounds::singleton(Decimal::ZERO)?;
        Ok(self.truncated_atanh_on(order, &zero, precision)?.polynomial)
    }

    /// Enclose atan(P(x)) in radians on a closed real interval. The
    /// signed tail bounds the error of [`Self::atan_series_at`] even
    /// outside the radius of convergence of the infinite series.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds, RealError};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let two = Bounds::singleton(Decimal::from(2))?;
    /// let model = x.truncated_atan_on(1, &two, 20)?;
    /// // atan(2) − 2 = −∫₀² t²/(1+t²) dt < 0.
    /// assert!(model.tail().as_bounds().1 < &Decimal::ZERO);
    /// assert_eq!(x.truncated_atanh_on(1, &two, 20), Err(RealError::Unresolved));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates [`Self::atan_series_at`] and interval arithmetic limits.
    /// Intermediate squares and powers can overflow for large inputs.
    pub fn truncated_atan_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Circular.model(self, order, domain, precision)
    }

    /// Enclose atanh(P(x)) on a closed real interval. A derivative
    /// residual bounds the signed tail of [`Self::atanh_series_at`].
    /// Every P must stay strictly between −1 and 1 on the interval
    /// joining zero to the entire domain.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if a Bernstein enclosure with
    /// one subdivision cannot establish this path condition, including
    /// when outward rounding alone reaches either pole. Propagates
    /// [`Self::atanh_series_at`] and interval arithmetic limits.
    pub fn truncated_atanh_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Hyperbolic.model(self, order, domain, precision)
    }
}

/// The two inverse tangents.
#[derive(Clone, Copy)]
enum Kind {
    /// Inverse tangent.
    Circular,
    /// Inverse hyperbolic tangent.
    Hyperbolic,
}

impl Kind {
    /// Enclose the function itself over `x`.
    fn constant(self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        match self {
            Self::Circular => {
                let mut meter = Meter::new(Limits::new(cx.precision()));
                Inverse::Atan.enclose(x, cx, &mut meter)
            }
            Self::Hyperbolic => taylor::atanh_bounds(x, cx),
        }
    }

    /// 1 + P² or 1 − P², which must be positive.
    /// Square a single interval to retain the sign of P² across zero.
    fn denominator(self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let one = Bounds::singleton(Decimal::ONE)?;
        let square = x.square_with(cx)?;
        let d = match self {
            Self::Circular => one.add_with(&square, cx)?,
            Self::Hyperbolic => one.sub_with(&square, cx)?,
        };
        if d.as_bounds().0 <= &Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        Ok(d)
    }

    /// Coefficients through `order` and a tail over `domain`.
    fn model(
        self,
        p: &BallPolynomial,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        let mut out = context(precision, order)?;
        let mut cx = guard_context(&out)?;
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let need_tail = !(domain.is_singleton() && domain.contains_zero());
        let a = if need_tail {
            p.all_terms(&mut cx)?
        } else {
            p.terms(order, &mut cx)?
        };
        let c = a.first().unwrap_or(&zero);
        let mut q = Vec::new();
        q.try_reserve_exact(order + 1)
            .map_err(|_| RealError::Limit)?;
        q.push(self.constant(c, &mut cx)?);
        let mut tail = zero.clone();
        if a.len() > 1 {
            // D = 1 ± P². A tail needs all powers, including those above
            // the requested prefix. The formal recurrence needs only n−1.
            let limit = if need_tail {
                p.degree_bound()
                    .checked_mul(2)
                    .ok_or(RealError::Limit)?
            } else {
                order.saturating_sub(1)
            };
            let mut d = convolve(&a, &a, limit, &mut cx)?;
            let (first, rest) = d.split_first_mut().ok_or(RealError::Unresolved)?;
            *first = self.denominator(c, &mut cx)?;
            if matches!(self, Self::Hyperbolic) {
                for term in rest {
                    *term = term.clone().try_neg()?;
                }
            }
            extend(&a, &d, &mut q, order, &mut cx)?;
            if need_tail {
                let path = RealSet::from(zero.hull(domain.clone()));
                let SetImage::Defined(image) =
                    path.polynomial_at(p.coefficients(), cx.precision(), 1)?
                else {
                    return Err(RealError::Unresolved);
                };
                let range = self.denominator(&image, &mut cx)?;
                tail = derivative_error(&a, &d, &q, order, domain, &range, &mut cx)?
                    .round_with(&mut out)?;
            }
        }
        Ok(TruncatedPolynomial {
            polynomial: BallPolynomial::from_terms(q, &mut out)?,
            tail,
            domain: domain.clone(),
        })
    }
}

/// Solve D F' = P' in ascending powers, then integrate term by term.
/// Keeping derivative coefficients avoids re-multiplying rounded terms.
fn extend(
    a: &[Bounds],
    d: &[Bounds],
    q: &mut Vec<Bounds>,
    order: usize,
    cx: &mut Context,
) -> Result<(), RealError> {
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let (constant, rest) = d.split_first().ok_or(RealError::Unresolved)?;
    let mut negated = Vec::<Bounds>::new();
    negated
        .try_reserve_exact(order)
        .map_err(|_| RealError::Limit)?;
    for k in 1..=order {
        let factor = Bounds::singleton(Decimal::from(k))?;
        let mut value = a.get(k).unwrap_or(&zero).mul_with(&factor, cx)?;
        for (term, prior) in rest.iter().zip(negated.iter().rev()) {
            value = term.mul_add_with(prior, &value, cx)?;
        }
        let derivative = value.div_with(constant, cx)?;
        q.push(derivative.div_with(&factor, cx)?);
        negated.push(derivative.try_neg()?);
    }
    Ok(())
}
