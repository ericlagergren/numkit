//! Bound analytic tails from finite differential residuals.

use alloc::vec::Vec;

use numkit::{Context, ConversionError, Decimal};

use super::{BallPolynomial, DEGREE, TruncatedPolynomial, context};
use crate::{Bounds, RealError};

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
    /// use numkit_real::{BallPolynomial, Bounds};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let model = x.truncated_exp_on(8, &domain, 16)?;
    /// // On [−1, 1], the degree-eight remainder is at most e/9!.
    /// assert!(model.tail().as_bounds().1 < &Decimal::new(8, 6));
    /// assert!(model.bounds_at(16, 0)?.contains(Decimal::ONE));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects orders above 64 and precision outside 1 to 4,096 digits.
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
        let mut cx = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            integer(0)?
        } else {
            let a = magnitudes(self, &mut cx)?;
            let q = magnitudes(&polynomial, &mut cx)?;
            let radius = magnitude(domain)?;
            let residual = integrated_residual(&a, &q, order, &radius, &mut cx)?;
            // For 0 ≤ t ≤ 1, |P(x)−P(tx)| ≤ sum_{i>0} |a_i| r^i.
            // The integrating factor exp(P(x)−P(tx)) is at most exp(change).
            let mut change = integer(0)?;
            for ai in a.iter().skip(1).rev() {
                change = change.add_with(ai, &mut cx)?.mul_with(&radius, &mut cx)?;
            }
            let bound = residual.mul_with(&change.exp_with(&mut cx)?, &mut cx)?;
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
    /// use numkit_real::{BallPolynomial, Bounds};
    /// let x = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let (s, c) = x.truncated_sin_cos_on(3, &domain, 16)?;
    /// // On [−1,1] the joint remainder after degree three is at most 1/24.
    /// assert!(s.tail().as_bounds().1 < &Decimal::new(42,3));
    /// assert_eq!(s.tail(), c.tail());
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects orders above 64 and precision outside 1 to 4,096 digits.
    /// Propagates circular argument reduction and arithmetic limits.
    pub fn truncated_sin_cos_on(
        &self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<(TruncatedPolynomial, TruncatedPolynomial), RealError> {
        let mut output = context(precision, order)?;
        let (sine, cosine) = self.sin_cos_series_at(order, precision)?;
        let tail = if self.degree_bound() == 0 || (domain.is_singleton() && domain.contains_zero())
        {
            integer(0)?
        } else {
            let mut cx = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
            let a = magnitudes(self, &mut cx)?;
            let q = pair_norms(&sine, &cosine, &mut cx)?;
            let radius = magnitude(domain)?;
            // The homogeneous error equation rotates the residual.
            // Every real rotation has Euclidean operator norm one.
            let mut bound = integrated_residual(&a, &q, order, &radius, &mut cx)?;
            if q.len() == 1 && bound.as_bounds().1 > &Decimal::from(2) {
                // Constant prefixes and true function values are unit vectors.
                bound = integer(2)?;
            }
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

fn symmetric(bound: Bounds, output: &mut Context) -> Result<Bounds, ConversionError> {
    let upper = bound.round_with(output)?.into_bounds().1;
    Bounds::new(-&upper, upper)
}

// The exact constant pair lies on the unit circle. For j ≥ 1 the
// Euclidean norm is bounded by |s_j| + |c_j|. Leading singleton
// zeros removed from either output still contribute zero.
fn pair_norms(
    sine: &BallPolynomial,
    cosine: &BallPolynomial,
    cx: &mut Context,
) -> Result<Vec<Bounds>, ConversionError> {
    let s = magnitudes(sine, cx)?;
    let c = magnitudes(cosine, cx)?;
    let zero = integer(0)?;
    let mut q = alloc::vec![integer(1)?];
    for j in 1..s.len().max(c.len()) {
        q.push(
            s.get(j)
                .unwrap_or(&zero)
                .add_with(c.get(j).unwrap_or(&zero), cx)?,
        );
    }
    Ok(q)
}

fn integer(n: usize) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n as u32))
}

fn magnitude(x: &Bounds) -> Result<Bounds, ConversionError> {
    let (a, b) = x.as_bounds();
    Bounds::singleton(if a.total_cmp_abs(b).is_gt() {
        a.abs()
    } else {
        b.abs()
    })
}

fn magnitudes(p: &BallPolynomial, cx: &mut Context) -> Result<Vec<Bounds>, ConversionError> {
    p.terms(DEGREE, cx)?.iter().map(magnitude).collect()
}

// For Y = exp(P) or Y = (sin(P), cos(P)), write Y' = P' J Y
// with J the identity or a quarter turn. The degree-n prefix Q obeys
// Q' = P' J Q through degree n−1. Integrating the remaining products
// along the segment from 0 to x gives (i/k) |a_i| ‖q_j‖ r^k for
// k = i+j > n, before any amplification by the homogeneous equation.
fn integrated_residual(
    a: &[Bounds],
    q: &[Bounds],
    order: usize,
    radius: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, ConversionError> {
    let mut tail = integer(0)?;
    // Horner evaluation includes powers through degree(P) + order.
    for k in (1..a.len() + order).rev() {
        let mut coefficient = integer(0)?;
        if k > order {
            let divisor = integer(k)?;
            for (i, ai) in a.iter().enumerate().take(k + 1).skip(k - order) {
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
