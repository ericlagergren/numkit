//! Graeffe root squaring after a direct circle test is inconclusive.

use alloc::vec::Vec;

use super::{super::real, Coefficient, ComplexBallPolynomial, RealError, context, dominance};
use crate::{Ball, Complex, Decimal};

/// Most root squarings a caller can request.
const MAX_SQUARINGS: usize = 8;

impl ComplexBallPolynomial {
    /// Try to certify the count inside a disk, allowing up to eight
    /// Graeffe root squarings if [`Self::count_roots_in_disk_at`] is
    /// inconclusive. A zero budget performs just the original test.
    ///
    /// `Some(k)` certifies k interior roots with multiplicity and no
    /// boundary roots for every allowed polynomial. `Some(0)` excludes
    /// roots from the closed disk. `None` is inconclusive, including
    /// when the family contains the zero polynomial or a boundary root.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    ///
    /// let coefficient = |x: i32| -> Result<_, RealError> {
    ///     Ok(Complex::new(
    ///         Ball::new(Decimal::from(x), Decimal::ZERO)?,
    ///         Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    ///     ))
    /// };
    /// // The roots of z² + z + 2 both have modulus sqrt(2).
    /// let p = ComplexBallPolynomial::new(&[coefficient(1)?, coefficient(1)?, coefficient(2)?])?;
    /// let center = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let count = p.count_roots_with_graeffe_at(&center, &Decimal::ONE, 2, 16)?;
    /// assert_eq!(count, Some(0));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than eight squarings or
    /// precision outside 1 through 4096 digits. Disk validation and
    /// arithmetic errors propagate as in [`Self::count_roots_in_disk_at`].
    /// Repeated products can exhaust the arithmetic range.
    pub fn count_roots_with_graeffe_at(
        &self,
        center: &Complex<Decimal>,
        radius: &Decimal,
        max_squarings: usize,
        precision: usize,
    ) -> Result<Option<usize>, RealError> {
        if max_squarings > MAX_SQUARINGS {
            return Err(RealError::Limit);
        }
        let direct = self.count_roots_in_disk_at(center, radius, precision)?;
        if direct.is_some() || max_squarings == 0 {
            return Ok(direct);
        }
        if self.coefficients.iter().all(Coefficient::contains_zero) {
            return Ok(None);
        }

        // Map the original disk to the unit disk before squaring.
        let shift = Coefficient::new(
            Ball::new(center.re.clone(), Decimal::ZERO)?,
            Ball::new(center.im.clone(), Decimal::ZERO)?,
        );
        let affine = Self::new(&[real(radius.clone())?, shift])?;
        let mut p = self.compose_at(&affine, precision)?;
        let mut cx = context(precision, 0)?;
        for _ in 0..max_squarings {
            p = p.graeffe_step(precision)?;
            if let Some(count) = dominance(&p, &Decimal::ONE, &mut cx)? {
                return Ok(Some(count));
            }
        }
        Ok(None)
    }

    /// A polynomial whose roots are the squares of the original roots.
    /// P(z) = E(z²) + z O(z²). For t = z² form
    /// P(z)P(−z) = E(t)² − t O(t)² without generating powers above 64.
    fn graeffe_step(&self, precision: usize) -> Result<Self, RealError> {
        let degree = self.degree_bound();
        let mut even = Vec::new();
        let mut odd = Vec::new();
        for (j, c) in self.coefficients.iter().enumerate() {
            if (degree - j).is_multiple_of(2) {
                even.push(c.clone());
            } else {
                odd.push(c.clone());
            }
        }
        let e = Self::normalized(even);
        let o = Self::normalized(odd);
        let a = e.mul_at(&e, precision)?;
        let mut b = o.mul_at(&o, precision)?;
        if !b.coefficients.is_empty() {
            b.coefficients.push(real(Decimal::ZERO)?);
        }
        a.sub_at(&b, precision)
    }
}
