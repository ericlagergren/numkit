//! Uniform disk counts by strict dominance of one translated term.

use numkit::{Ball, Complex, Context, Decimal};

use super::{Coefficient, ComplexBallPolynomial, RealError, context};
use crate::Bounds;

impl ComplexBallPolynomial {
    /// Try to certify a common root count for all polynomials in the
    /// coefficient boxes, using a sufficient test from Rouché's theorem.
    ///
    /// `Some(k)` proves exactly k roots counted with multiplicity in the
    /// open disk, and no roots on its boundary. `Some(0)` excludes roots
    /// from the closed disk. `None` is inconclusive, including for the
    /// zero polynomial. It makes no claim about roots on the circle.
    ///
    /// The center and radius are exact decimal inputs. Translate the
    /// polynomial by the center, then seek one term whose modulus on
    /// the circle strictly exceeds the sum of all other term moduli.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit_real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let unit = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let p = ComplexBallPolynomial::new(&[unit.clone(), z, unit])?;
    /// let center = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// // z² + 1 has both roots inside the larger disk.
    /// assert_eq!(p.count_roots_in_disk_at(&center, &Decimal::from(2), 16)?, Some(2));
    /// assert_eq!(p.count_roots_in_disk_at(&center, &Decimal::ONE, 16)?, None);
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for precision outside 1 through 4096
    /// digits and [`RealError::Domain`] for nonfinite coordinates or a
    /// nonpositive or nonfinite radius. Propagates arithmetic limits.
    pub fn count_roots_in_disk_at(
        &self,
        center: &Complex<Decimal>,
        radius: &Decimal,
        precision: usize,
    ) -> Result<Option<usize>, RealError> {
        let mut cx = context(precision, 0)?;
        if !center.re.is_finite()
            || !center.im.is_finite()
            || !radius.is_finite()
            || radius <= &Decimal::ZERO
        {
            return Err(RealError::Domain);
        }
        if center.re.is_zero() && center.im.is_zero() {
            return dominance(self, radius, &mut cx);
        }
        let shift = Coefficient::new(
            Ball::new(center.re.clone(), Decimal::ZERO)?,
            Ball::new(center.im.clone(), Decimal::ZERO)?,
        );
        let shifted = self.taylor_shift_at(&shift, precision)?;
        dominance(&shifted, radius, &mut cx)
    }
}

fn dominance(
    p: &ComplexBallPolynomial,
    radius: &Decimal,
    cx: &mut Context,
) -> Result<Option<usize>, RealError> {
    let r = Bounds::singleton(radius.clone())?;
    let mut power = Bounds::singleton(Decimal::ONE)?;
    let mut best = Bounds::singleton(Decimal::ZERO)?;
    let mut others = best.clone();
    let mut degree = 0;
    for (k, c) in p.coefficients.iter().rev().enumerate() {
        if k != 0 {
            power = power.mul_with(&r, cx)?;
        }
        let magnitude = c.abs_with(cx)?.interval_with(cx)?;
        let mut term = magnitude.mul_with(&power, cx)?;
        // Only a term with the greatest lower bound can pass. Accumulate
        // every other term directly, avoiding any rounded subtraction.
        if term.as_bounds().0 > best.as_bounds().0 {
            core::mem::swap(&mut term, &mut best);
            degree = k;
        }
        others = others.add_with(&term, cx)?;
    }
    Ok((best.as_bounds().0 > others.as_bounds().1).then_some(degree))
}

mod graeffe;
