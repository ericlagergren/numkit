//! Principal inverse sine, cosine and hyperbolic series from reciprocal roots.
use alloc::vec::Vec;

use super::{BallPolynomial, TruncatedPolynomial, context, convolve, guard_context, roots::Root};
use crate::{
    Context, Decimal,
    real::{Bounds, Limits, RealError, adaptive::Meter, series::Inverse, taylor},
};

impl BallPolynomial {
    /// Enclose the coefficients of asin(P(x)) in radians about zero
    /// through degree `order`. A constant polynomial may include ±1.
    /// For a tail bound see [`Self::truncated_asin_on`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if P(0) misses [−1, 1] and
    /// [`RealError::Unresolved`] for partial overlap. A nonconstant
    /// polynomial requires P(0) strictly inside (−1, 1), even at order zero.
    /// Rounding onto a boundary also gives `Unresolved`. Returns
    /// [`RealError::Limit`] for unsupported order, precision, or storage.
    /// Arithmetic and scalar evaluation limits propagate.
    pub fn asin_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Kind::Asin.series(self, order, precision)
    }

    /// Enclose the coefficients of acos(P(x)) in radians about zero
    /// through degree `order`. See [`Self::truncated_acos_on`] for a tail.
    ///
    /// # Errors
    ///
    /// As for [`Self::asin_series_at`], including the policy at ±1.
    pub fn acos_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Kind::Acos.series(self, order, precision)
    }

    /// Enclose the coefficients of asinh(P(x)) about zero through degree
    /// `order`. See [`Self::truncated_asinh_on`] for a tail.
    ///
    /// # Errors
    ///
    /// Accepts every real constant with the order, precision and
    /// arithmetic limits of [`Self::asin_series_at`].
    pub fn asinh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Kind::Asinh.series(self, order, precision)
    }

    /// Enclose the coefficients of acosh(P(x)) about zero through degree
    /// `order`. See [`Self::truncated_acosh_on`] for a tail.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for P(0) strictly below one and
    /// [`RealError::Unresolved`] for partial overlap. Only constant
    /// polynomials can touch one. Shares the order, precision and
    /// arithmetic limits of [`Self::asin_series_at`].
    pub fn acosh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Kind::Acosh.series(self, order, precision)
    }

    /// Enclose asin(P(x)) in radians on a closed real interval. The
    /// signed remainder covers the error of [`Self::asin_series_at`].
    /// Evaluate each coefficient choice consistently along the path
    /// from zero to each argument.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds, RealError};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// let a = x.truncated_asin_on(1, &half, 24)?;
    /// let b = x.truncated_acos_on(1, &half, 24)?;
    /// assert!(a.tail().as_bounds().0 > &Decimal::ZERO);
    /// assert_eq!(a.tail().clone().try_neg()?, *b.tail());
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// For nonconstant P, a Bernstein enclosure with one split must
    /// prove −1 < P < 1 throughout the interval joining zero to the
    /// domain. Otherwise returns [`RealError::Unresolved`]. Propagates
    /// [`Self::asin_series_at`] and interval arithmetic limits.
    pub fn truncated_asin_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Asin.model(self, order, domain, precision)
    }

    /// Enclose acos(P(x)) in radians on a closed real interval. The
    /// signed remainder covers the error of [`Self::acos_series_at`].
    ///
    /// # Errors
    ///
    /// As for [`Self::truncated_asin_on`], including the path condition.
    pub fn truncated_acos_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Acos.model(self, order, domain, precision)
    }

    /// Enclose asinh(P(x)) on a closed real interval. The signed error
    /// of [`Self::asinh_series_at`] remains valid outside the radius of
    /// convergence of the infinite series.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::asinh_series_at`] and interval arithmetic
    /// limits, including overflow of intermediate squares and powers.
    pub fn truncated_asinh_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Asinh.model(self, order, domain, precision)
    }

    /// Enclose acosh(P(x)) on a closed real interval with the signed
    /// remainder of [`Self::acosh_series_at`].
    ///
    /// # Errors
    ///
    /// For nonconstant P, a Bernstein enclosure with one split must
    /// prove P > 1 throughout the interval joining zero to the domain.
    /// Otherwise returns [`RealError::Unresolved`]. Propagates
    /// [`Self::acosh_series_at`] and interval arithmetic limits.
    pub fn truncated_acosh_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        Kind::Acosh.model(self, order, domain, precision)
    }
}

/// The functions whose derivative divides by a square root.
#[derive(Clone, Copy)]
enum Kind {
    /// Inverse sine.
    Asin,
    /// Inverse cosine.
    Acos,
    /// Inverse hyperbolic sine.
    Asinh,
    /// Inverse hyperbolic cosine.
    Acosh,
}

impl Kind {
    /// Coefficients through `order`, without a tail.
    fn series(
        self,
        p: &BallPolynomial,
        order: usize,
        precision: usize,
    ) -> Result<BallPolynomial, RealError> {
        Ok(self
            .model(p, order, &Bounds::singleton(Decimal::ZERO)?, precision)?
            .polynomial)
    }

    /// Enclose the function itself over `x`.
    fn constant(self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        match self {
            Self::Asinh => taylor::asinh_bounds(x, cx),
            Self::Acosh => taylor::acosh_bounds(x, cx),
            Self::Asin | Self::Acos => {
                let f = if matches!(self, Self::Asin) {
                    Inverse::Asin
                } else {
                    Inverse::Acos
                };
                let mut meter = Meter::new(Limits::new(cx.precision()));
                f.enclose(x, cx, &mut meter)
            }
        }
    }

    /// D is the radicand in F′ = ±P′/√D. Square one interval to
    /// retain D ≥ 1 for asinh even when the path crosses zero.
    fn radicand(self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let one = Bounds::singleton(Decimal::ONE)?;
        let square = x.square_with(cx)?;
        let d = match self {
            Self::Asin | Self::Acos => one.sub_with(&square, cx)?,
            Self::Asinh => one.add_with(&square, cx)?,
            Self::Acosh if x.as_bounds().0 <= &Decimal::ONE => return Err(RealError::Unresolved),
            Self::Acosh => square.sub_with(&one, cx)?,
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
        if p.degree_bound() > 0 {
            let d0 = self.radicand(c, &mut cx)?;
            let range = if need_tail {
                let path = p.path_range(domain, cx.precision())?;
                Some(self.radicand(&path, &mut cx)?)
            } else {
                None
            };
            let weights = self.weights(&a, &d0, order, range.as_ref(), &mut cx)?;
            let count = if need_tail {
                a.len()
                    .saturating_sub(2)
                    .checked_add(weights.len())
                    .ok_or(RealError::Limit)?
            } else {
                order
            };
            let terms = integrate(&a, &weights, matches!(self, Self::Acos), count, &mut cx)?;
            if need_tail {
                for coeff in terms.iter().skip(order).rev() {
                    tail = tail.mul_add_with(domain, coeff, &mut cx)?;
                }
                if !(tail.is_singleton() && tail.contains_zero()) {
                    let power = domain.powi_with(
                        i32::try_from(order + 1).map_err(|_| RealError::Limit)?,
                        &mut cx,
                    )?;
                    tail = tail.mul_with(&power, &mut cx)?.round_with(&mut out)?;
                }
            }
            q.extend(terms.into_iter().take(order));
        }
        Ok(TruncatedPolynomial {
            polynomial: BallPolynomial::from_terms(q, &mut out)?,
            tail,
            domain: domain.clone(),
        })
    }

    /// Prefix of R = 1/√D through n−1, then separate coefficient
    /// enclosures for the signed residual along the path, if requested.
    #[expect(clippy::indexing_slicing, reason = "r already has n coefficients")]
    fn weights(
        self,
        a: &[Bounds],
        d0: &Bounds,
        n: usize,
        range: Option<&Bounds>,
        cx: &mut Context,
    ) -> Result<Vec<Bounds>, RealError> {
        let one = Bounds::singleton(Decimal::ONE)?;
        if n == 0 {
            // Integrate P′ times the entire reciprocal-root range.
            return match range {
                Some(d) => {
                    let mut out = Vec::new();
                    out.try_reserve_exact(1).map_err(|_| RealError::Limit)?;
                    out.push(one.div_with(&d.sqrt_with(cx)?, cx)?);
                    Ok(out)
                }
                None => Ok(Vec::new()),
            };
        }
        let limit = if range.is_some() {
            a.len()
                .saturating_sub(1)
                .checked_mul(2)
                .ok_or(RealError::Limit)?
        } else {
            n - 1
        };
        let square = convolve(a, a, limit, cx)?;
        let mut normalized = Vec::new();
        normalized
            .try_reserve_exact(square.len().saturating_sub(1))
            .map_err(|_| RealError::Limit)?;
        for term in square.into_iter().skip(1) {
            let b = if matches!(self, Self::Asin | Self::Acos) {
                term.try_neg()?
            } else {
                term
            };
            normalized.push(b.div_with(d0, cx)?);
        }
        let total = if range.is_some() {
            n.checked_add(normalized.len()).ok_or(RealError::Limit)?
        } else {
            n
        };
        let mut r = Vec::new();
        r.try_reserve_exact(total).map_err(|_| RealError::Limit)?;
        r.push(one.div_with(&d0.sqrt_with(cx)?, cx)?);
        for k in 1..n {
            r.push(Root::Reciprocal.coefficient(&normalized, &r, k, cx)?);
        }
        if let Some(d) = range {
            // R(y) − R_{n−1}(y) has terms ρₖ yᵏ times a weighted
            // average of D₀/√(D(y)D(ty)) over 0 ≤ t ≤ 1. Bound each
            // separately *before* the outer integration with P′.
            let factor = d0.div_with(d, cx)?;
            for k in n..total {
                let rho = Root::Reciprocal.coefficient(&normalized, &r[..n], k, cx)?;
                r.push(rho.mul_with(&factor, cx)?);
            }
        }
        Ok(r)
    }
}

/// Integrate ±P′ R. For k > n each contributing weight can vary
/// independently with y = tx. Averaging against k t^(k−1) preserves
/// its interval. Return powers 1 through `count`.
fn integrate(
    a: &[Bounds],
    weights: &[Bounds],
    negate: bool,
    count: usize,
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    let mut slope = Vec::new();
    slope
        .try_reserve_exact(a.len().saturating_sub(1))
        .map_err(|_| RealError::Limit)?;
    for (j, coeff) in a.iter().enumerate().skip(1) {
        let j_signed = i64::try_from(j).map_err(|_| RealError::Limit)?;
        let factor = if negate { -j_signed } else { j_signed };
        slope.push(coeff.mul_with(&Bounds::singleton(Decimal::from(factor))?, cx)?);
    }
    let mut terms = convolve(&slope, weights, count.saturating_sub(1), cx)?;
    for (i, term) in terms.iter_mut().enumerate() {
        let divisor = i.checked_add(1).ok_or(RealError::Limit)?;
        *term = term.div_with(&Bounds::singleton(Decimal::from(divisor))?, cx)?;
    }
    Ok(terms)
}
