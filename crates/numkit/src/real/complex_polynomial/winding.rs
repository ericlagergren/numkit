//! Root counts from axis half-planes covering a rectangular contour.
use alloc::vec::Vec;

use variation::Variation;

use super::{Coefficient, ComplexBallPolynomial, RealError, context};
use crate::{
    Ball, Complex, Decimal,
    real::{Bounds, newton::midpoint},
};

mod variation;

/// Most contour splits a caller can request.
const SPLIT_LIMIT: usize = 1024;

impl ComplexBallPolynomial {
    /// Try to count roots inside a rectangle with the given real and
    /// imaginary coordinate intervals. Treat the endpoints as exact.
    ///
    /// `Some(k)` certifies that every polynomial in the coefficient
    /// boxes has exactly k roots in the open rectangle, counted with
    /// multiplicity, and no roots on its boundary. `Some(0)` excludes
    /// roots from the entire closed rectangle. `None` is inconclusive,
    /// including if the coefficient choices admit the zero polynomial.
    ///
    /// Traverse the boundary counterclockwise. Enclose each edge image
    /// by interval Horner evaluation. From degree eight, also try a
    /// point evaluation with a variation bound on inconclusive pieces.
    /// Bisect if both components might still vanish. The global budget
    /// of `max_splits` covers all four edges. Exhaustion or a midpoint
    /// rounded to an endpoint gives `None`. Increasing precision or
    /// the budget may help.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal as D};
    /// use numkit::real::{Bounds, ComplexBallPolynomial, RealError};
    /// let zero = Ball::new(D::ZERO, D::ZERO)?;
    /// let one = Complex::new(Ball::new(D::ONE, D::ZERO)?, zero.clone());
    /// let p = ComplexBallPolynomial::new(&[
    ///     one.clone(), Complex::new(zero.clone(), zero), one,
    /// ])?;
    /// let x = Bounds::new(-D::ONE, D::ONE)?;
    /// let y = Bounds::new(D::ZERO, D::from(2))?;
    /// // The root i of z²+1 is inside, −i is below the rectangle.
    /// assert_eq!(p.count_roots_in_rectangle_at(&x, &y, 32, 16)?, Some(1));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for zero width or height and
    /// [`RealError::Limit`] for more than 1,024 splits or precision
    /// outside 1 through 4,096 digits. Arithmetic limits propagate
    /// except in the optional variation test, which falls back to
    /// bisection if its intermediate bounds are unrepresentable.
    pub fn count_roots_in_rectangle_at(
        &self,
        real: &Bounds,
        imag: &Bounds,
        max_splits: usize,
        precision: usize,
    ) -> Result<Option<usize>, RealError> {
        let mut cx = context(precision, 0)?;
        if max_splits > SPLIT_LIMIT {
            return Err(RealError::Limit);
        }
        if real.is_singleton() || imag.is_singleton() {
            return Err(RealError::Domain);
        }
        if self.coefficients.iter().all(|c| c.contains_zero()) {
            return Ok(None);
        }
        if self.degree_bound() == 0 {
            return Ok(Some(0));
        }

        let (left, right) = real.as_bounds();
        let (bottom, top) = imag.as_bounds();
        let mut splits = 0;
        let mut pending = Vec::new();
        let mut labels = Vec::new();
        let mut variation = None;
        for (span, fixed, horizontal, reversed) in [
            (real, bottom, true, false),
            (imag, right, false, false),
            (real, top, true, true),
            (imag, left, false, true),
        ] {
            let axis = Ball::new(fixed.clone(), Decimal::ZERO)?;
            pending.push(span.clone());
            while let Some(piece) = pending.pop() {
                let varying = Ball::from_interval_with(piece.clone(), &mut cx)?;
                let z = if horizontal {
                    Complex::new(varying, axis.clone())
                } else {
                    Complex::new(axis.clone(), varying)
                };
                let mut label = half_plane(&self.evaluate_at(&z, precision)?);
                if label.is_none() && self.degree_bound() >= 8 {
                    // Failure of this optional, tighter test leaves the
                    // ordinary bisection path and its budget intact.
                    let bound = variation.get_or_insert_with(|| Variation::new(self, cx));
                    label = bound.label(&z, cx).ok().flatten();
                }
                if let Some(label) = label {
                    labels.push(label);
                    continue;
                }
                if splits == max_splits {
                    return Ok(None);
                }
                let mid = midpoint(&piece, &mut cx)?.into_bounds().0;
                let (lo, hi) = piece.into_bounds();
                if mid <= lo || mid >= hi {
                    return Ok(None);
                }
                splits += 1;
                let low = Bounds::new(lo, mid.clone())?;
                let high = Bounds::new(mid, hi)?;
                // Keep both pieces closed. Visit the first piece in
                // contour order before the other on this LIFO stack.
                let (first, last) = if reversed { (high, low) } else { (low, high) };
                pending.push(last);
                pending.push(first);
            }
        }
        Ok(winding(&labels).filter(|n| *n <= self.degree_bound()))
    }
}

/// Label a strict containing half-plane by the argument of its center
/// direction in quarter turns. A box touching both axes needs refinement.
fn half_plane(z: &Coefficient) -> Option<i32> {
    for (label, component) in [(0, &z.re), (1, &z.im)] {
        if component.center() > component.radius() {
            return Some(label);
        }
        if component.center() < &-component.radius() {
            return Some(label + 2);
        }
    }
    None
}

/// Count the turns of a closed contour around zero.
/// Consecutive open half-planes share an endpoint image. Their lifted
/// argument intervals of width π overlap for exactly one of the steps
/// −1, 0 or 1. Closing the cycle gives the winding in quarter turns.
fn winding(labels: &[i32]) -> Option<usize> {
    let mut turns = 0i32;
    for (a, b) in labels.iter().zip(labels.iter().cycle().skip(1)) {
        turns += match (b - a).rem_euclid(4) {
            0 => 0,
            1 => 1,
            3 => -1,
            _ => return None,
        };
    }
    if turns % 4 != 0 {
        return None;
    }
    usize::try_from(turns / 4).ok()
}
