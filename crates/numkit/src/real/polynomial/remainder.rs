//! Bound analytic tails from finite differential residuals.

use alloc::vec::Vec;

use super::{BallPolynomial, TruncatedPolynomial, context, formal::Pair, guard_context};
use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, RealError},
};

impl BallPolynomial {
    /// Enclose exp(P(x)) by the coefficients from [`Self::exp_series_at`]
    /// and a separate uniform additive tail on `domain`. P is a finite
    /// polynomial. Higher powers of P and products discarded when
    /// computing the retained series all contribute to the tail.
    ///
    /// The expansion is about zero even when the interval excludes zero.
    /// With r the largest magnitude on `domain`, the bound applies for
    /// every |x| ≤ r. Narrower intervals can still benefit from a tighter
    /// polynomial evaluation using [`TruncatedPolynomial::bounds_on`].
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let model = x.truncated_exp_on(8, &domain, 16)?;
    /// // On [−1, 1], the degree-eight remainder is at most e/9!.
    /// assert!(model.tail().as_bounds().1 < &Decimal::new(8, 6));
    /// assert!(model.bounds_at(16, 0)?.contains(Decimal::ONE));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects unsupported order, precision, or storage.
    /// Propagates unrepresentable bounds or uncertified exponentials.
    /// The majorant can overflow even when the function stays finite.
    pub fn truncated_exp_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedPolynomial, RealError> {
        let mut output = context(precision, order)?;
        let polynomial = self.exp_series_at(order, precision)?;
        let mut cx = guard_context(&output)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            integer(0)?
        } else {
            let a = magnitudes(self, &mut cx)?;
            let q = magnitudes(&polynomial, &mut cx)?;
            let radius = magnitude(domain)?;
            let bound = amplified_residual(&a, &q, order, &radius, &mut cx)?;
            symmetric(bound, &mut output)?
        };
        Ok(TruncatedPolynomial {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }

    /// Enclose sin(P(x)) and cos(P(x)) in radians on a closed real
    /// interval. P is a finite polynomial. The two series about zero
    /// share an additive tail bound from the Euclidean length of their
    /// joint remainder. Their coefficient balls are the same as for
    /// [`Self::sin_cos_series_at`].
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let (s, c) = x.truncated_sin_cos_on(3, &domain, 16)?;
    /// // On [−1,1] the joint remainder after degree three is at most 1/24.
    /// assert!(s.tail().as_bounds().1 < &Decimal::new(42,3));
    /// assert_eq!(s.tail(), c.tail());
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects unsupported order, precision, or storage.
    /// Propagates circular argument reduction and arithmetic limits.
    pub fn truncated_sin_cos_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<(TruncatedPolynomial, TruncatedPolynomial), RealError> {
        self.truncated_pair(order, domain, precision, Pair::Circular)
    }

    /// Enclose sinh(P(x)) and cosh(P(x)) on a closed real interval.
    /// Both returned models have the same symmetric additive tail.
    /// Its upper endpoint bounds the Euclidean norm of the two analytic
    /// tails together. The polynomial parts enclose the coefficients from
    /// [`Self::sinh_cosh_series_at`] about zero.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let (s, c) = x.truncated_sinh_cosh_on(3, &domain, 16)?;
    /// // The degree-three joint error on [−1,1] is bounded by e/24.
    /// assert!(s.tail().as_bounds().1 < &Decimal::new(114, 3));
    /// assert_eq!(s.tail(), c.tail());
    /// assert!(c.bounds_at(16, 0)?.contains(Decimal::ONE));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects unsupported order, precision, or storage.
    /// Propagates argument reduction and arithmetic limits. As with
    /// [`Self::truncated_exp_on`], the exponential growth bound can
    /// overflow even when the function stays finite.
    pub fn truncated_sinh_cosh_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<(TruncatedPolynomial, TruncatedPolynomial), RealError> {
        self.truncated_pair(order, domain, precision, Pair::Hyperbolic)
    }

    /// Enclose the joint error, including every term in the input.
    pub(super) fn truncated_pair(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
        pair: Pair,
    ) -> Result<(TruncatedPolynomial, TruncatedPolynomial), RealError> {
        let mut output = context(precision, order)?;
        let (sine, cosine) = self.pair_series(order, precision, pair)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            integer(0)?
        } else {
            let mut cx = guard_context(&output)?;
            let a = magnitudes(self, &mut cx)?;
            let q = pair_norms(&sine, &cosine, pair, &mut cx)?;
            let radius = magnitude(domain)?;
            let bound = match pair {
                Pair::Circular => {
                    // Every real rotation has Euclidean operator norm one.
                    let b = integrated_residual(&a, &q, order, &radius, &mut cx)?;
                    if q.len() == 1 && b.as_bounds().1 > &Decimal::from(2) {
                        // Constant prefixes and true values are unit vectors.
                        integer(2)?
                    } else {
                        b
                    }
                }
                Pair::Hyperbolic => amplified_residual(&a, &q, order, &radius, &mut cx)?,
            };
            symmetric(bound, &mut output)?
        };
        Ok((
            TruncatedPolynomial {
                polynomial: sine,
                tail: tail.clone(),
                domain: domain.clone(),
            },
            TruncatedPolynomial {
                polynomial: cosine,
                tail,
                domain: domain.clone(),
            },
        ))
    }
}

/// The interval from −`bound` to `bound`, rounded outward.
fn symmetric(bound: Bounds, output: &mut Context) -> Result<Bounds, ConversionError> {
    let upper = bound.round_with(output)?.into_bounds().1;
    Bounds::new(-&upper, upper)
}

/// Bound the size of each pair of sine and cosine coefficients.
/// Bound the Euclidean norm by |s_j| + |c_j|, even for j = 0 in
/// the hyperbolic case. Only the circular constant has norm one.
fn pair_norms(
    sine: &BallPolynomial,
    cosine: &BallPolynomial,
    pair: Pair,
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    let s = magnitudes(sine, cx)?;
    let c = magnitudes(cosine, cx)?;
    let zero = integer(0)?;
    let len = s
        .len()
        .max(c.len())
        .max(usize::from(matches!(pair, Pair::Circular)));
    let mut q = Vec::new();
    q.try_reserve_exact(len).map_err(|_| RealError::Limit)?;
    if matches!(pair, Pair::Circular) {
        q.push(integer(1)?);
    }
    for j in q.len()..s.len().max(c.len()) {
        q.push(
            s.get(j)
                .unwrap_or(&zero)
                .add_with(c.get(j).unwrap_or(&zero), cx)?,
        );
    }
    Ok(q)
}

/// An exact integer.
fn integer(n: usize) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

/// Greatest absolute value in `x`.
fn magnitude(x: &Bounds) -> Result<Bounds, ConversionError> {
    let (a, b) = x.as_bounds();
    Bounds::singleton(if a.total_cmp_abs(b).is_gt() {
        a.abs()
    } else {
        b.abs()
    })
}

/// Greatest absolute value of each coefficient, in ascending powers.
fn magnitudes(p: &BallPolynomial, cx: &mut Context) -> Result<Vec<Bounds>, RealError> {
    let terms = p.all_terms(cx)?;
    let mut out = Vec::new();
    out.try_reserve_exact(terms.len())
        .map_err(|_| RealError::Limit)?;
    for term in &terms {
        out.push(magnitude(term)?);
    }
    Ok(out)
}

/// The identity and the swap (u,v) ↦ (v,u) have operator norm one.
/// For either J, ‖exp((P(x) − P(tx)) J)‖₂ ≤ exp(Σ |aᵢ| rⁱ) for
/// 0 ≤ t ≤ 1, with the sum starting at i = 1.
fn amplified_residual(
    a: &[Bounds],
    q: &[Bounds],
    order: usize,
    radius: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let residual = integrated_residual(a, q, order, radius, cx)?;
    let mut change = integer(0)?;
    for ai in a.iter().skip(1).rev() {
        change = change.add_with(ai, cx)?.mul_with(radius, cx)?;
    }
    Ok(residual.mul_with(&change.exp_with(cx)?, cx)?)
}

/// Bound the integrated residual of a truncated exponential or pair.
/// Write Y' = P' J Y with J the identity, a quarter turn, or
/// an exchange of coordinates. The degree-n prefix Q obeys
/// Q' = P' J Q through degree n−1. Integrating the remaining products
/// along the segment from 0 to x gives (i/k) |a_i| ‖q_j‖ r^k for
/// k = i+j > n, before any amplification by the homogeneous equation.
fn integrated_residual(
    a: &[Bounds],
    q: &[Bounds],
    order: usize,
    radius: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let mut tail = integer(0)?;
    // Horner evaluation includes powers through degree(P) + order.
    let top = a.len().checked_add(order).ok_or(RealError::Limit)?;
    for k in (1..top).rev() {
        let mut coefficient = integer(0)?;
        if k > order {
            let divisor = integer(k)?;
            let end = k.checked_add(1).ok_or(RealError::Limit)?;
            for (i, ai) in a.iter().enumerate().take(end).skip(k - order) {
                // Omitted leading singleton zeros of Q contribute nothing.
                if let Some(qj) = q.get(k - i) {
                    let weight = integer(i)?.div_with(&divisor, cx)?;
                    let term = ai.mul_with(&weight, cx)?;
                    coefficient = term.mul_add_with(qj, &coefficient, cx)?;
                }
            }
        }
        tail = tail.add_with(&coefficient, cx)?.mul_with(radius, cx)?;
    }
    Ok(tail)
}
