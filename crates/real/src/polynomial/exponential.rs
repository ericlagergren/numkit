//! Bound the analytic tail from a finite differential residual.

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
            let bound = residual(&a, &q, order, &radius, &mut cx)?;
            let upper = bound.round_with(&mut output)?.into_bounds().1;
            Bounds::new(-&upper, upper)?
        };
        Ok(TruncatedPolynomial {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }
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

// For the exact degree-n prefix Q of exp(P), Q' agrees with P'Q through
// degree n−1. Thus E = exp(P)−Q has E(0) = 0 and E' = P'E + (P'Q−Q').
// Integrate each remaining term of P'Q along the segment from 0 to x.
// For k = i+j > n this gives (i/k) |a_i| |q_j| r^k before amplification.
fn residual(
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

    // For 0 ≤ t ≤ 1, |P(x)−P(tx)| ≤ sum_{i>0} |a_i| r^i.
    // The integrating factor exp(P(x)−P(tx)) is at most exp(change).
    let mut change = integer(0)?;
    for ai in a.iter().skip(1).rev() {
        change = change.add_with(ai, cx)?.mul_with(radius, cx)?;
    }
    tail.mul_with(&change.exp_with(cx)?, cx)
}
