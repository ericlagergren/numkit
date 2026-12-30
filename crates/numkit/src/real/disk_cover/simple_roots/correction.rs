//! Newton proposals followed by independent complete-cover checks.

use alloc::{borrow::Cow, vec::Vec};

use super::point;
use crate::{
    Complex, Context, Decimal,
    real::{ComplexBallPolynomial, RealError, complex_polynomial::context},
};

/// Maximum number of simultaneous Newton sweeps.
const MAX_STEPS: usize = 8;
/// Proposed center of a root disk.
type Center = Complex<Decimal>;
/// Center and radius of a certified disk.
type Disk = (Center, Decimal);

impl ComplexBallPolynomial {
    /// Try to certify a complete simple-root cover, correcting the
    /// proposed centers with at most `max_steps` Newton sweeps.
    ///
    /// Check the supplied centers first. On failure, form simultaneous
    /// updates from enclosures of P(z) / P′(z). Only the independent
    /// [disk search](Self::certify_simple_roots_at) can establish success.
    /// Each search allows `max_halvings` radius reductions per center.
    ///
    /// A returned vector gives the final center and positive radius for
    /// each input slot. For every polynomial in the family the closed
    /// disks are disjoint, contain one simple root each in their interiors
    /// and cover all roots. Ordering tracks the numerical iterates. There
    /// is no guarantee about a particular root or basin of attraction.
    ///
    /// `None` is inconclusive, including repeated roots, coincident
    /// centers, an unresolved derivative, total stagnation or budget
    /// exhaustion. An individual stationary center may remain fixed
    /// while others move.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let f = ComplexBallPolynomial::new(&[one.clone(), z, one])?;
    /// let seeds = [-2, 2].map(|y| Complex::new(Decimal::ZERO, Decimal::from(y)));
    /// let disks = f.correct_simple_roots_at(&seeds, 1, 0, 16)?.ok_or(RealError::Unresolved)?;
    /// assert_eq!(disks[1].0.im, Decimal::new(125, 2));
    /// assert_eq!(disks[1].1, Decimal::new(625, 3));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than 64 centers, more than
    /// eight sweeps or halvings, or precision outside 1 through 4096
    /// digits. Nonfinite coordinates give [`RealError::Domain`].
    /// Arithmetic errors in the sweeps or cover tests propagate.
    pub fn correct_simple_roots_at(
        &self,
        centers: &[Center],
        max_steps: usize,
        max_halvings: usize,
        precision: usize,
    ) -> Result<Option<Vec<Disk>>, RealError> {
        let mut cx = context(precision, 0)?;
        if max_steps > MAX_STEPS {
            return Err(RealError::Limit);
        }
        let mut current = Cow::Borrowed(centers);
        for step in 0..=max_steps {
            if let Some(radii) = self.certify_simple_roots_at(&current, max_halvings, precision)? {
                let disks = current.into_owned().into_iter().zip(radii).collect();
                return Ok(Some(disks));
            }
            let coefficients = self.coefficients();
            if step == max_steps
                || coefficients.len() != current.len() + 1
                || coefficients.first().is_none_or(|c| c.contains_zero())
                || collision(&current)
            {
                return Ok(None);
            }
            let Some(next) = sweep(self, &current, precision, &mut cx)? else {
                return Ok(None);
            };
            current = Cow::Owned(next);
        }
        Ok(None)
    }
}

/// Check whether two proposals coincide.
fn collision(centers: &[Center]) -> bool {
    centers
        .iter()
        .enumerate()
        .any(|(i, z)| centers.iter().take(i).any(|prior| prior == z))
}

/// Build a fresh vector from the previous one. If a single slope cannot
/// be separated from zero the entire proposal is abandoned.
fn sweep(
    p: &ComplexBallPolynomial,
    centers: &[Center],
    precision: usize,
    cx: &mut Context,
) -> Result<Option<Vec<Center>>, RealError> {
    let mut next = Vec::with_capacity(centers.len());
    for center in centers {
        let z = point(center)?;
        let (value, slope) = p.evaluate_with_derivative_at(&z, precision)?;
        if slope.contains_zero() || slope.norm_sqr_with(cx)?.contains(&Decimal::ZERO) {
            return Ok(None);
        }
        let delta = value.div_with(&slope, cx)?;
        if delta.re.center().is_zero() && delta.im.center().is_zero() {
            next.push(center.clone());
            continue;
        }
        let trial = z.sub_with(&delta, cx)?;
        next.push(Center::new(
            trial.re.center().clone(),
            trial.im.center().clone(),
        ));
    }
    Ok((next != centers).then_some(next))
}
